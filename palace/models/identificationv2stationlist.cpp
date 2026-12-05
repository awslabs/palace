// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2stationlist.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <initializer_list>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <fmt/format.h>
#include <nlohmann/json.hpp>
#include "models/identificationv2sections.hpp"
#include "models/identificationv2sha256.hpp"
#include "models/surfaceresponseidentification.hpp"
#include "utils/npyarray.hpp"
#include "utils/outputfile.hpp"

namespace palace::identv2
{

namespace
{

// The cuts that stay of increasing positions w (the recorder's rule, pieces and
// sub-stretches alike): the first and the last always; a cut within tau_id of the one
// before it goes; the end wins over the last cut before it when that one lies within tau_id
// of it (*end_drop is then its index, else 0).
std::vector<char> KeptCuts(const std::vector<double> &w, double tau_id,
                           std::size_t *end_drop)
{
  const std::size_t n = w.size();
  std::vector<char> keep(n, 1);
  for (std::size_t i = 1; i + 1 < n; i++)
  {
    keep[i] = w[i] - w[i - 1] > tau_id;
  }
  std::size_t i2 = 0;
  for (std::size_t i = n - 1; i2 == 0 && i-- > 1;)
  {
    i2 = keep[i] ? i : 0;
  }
  *end_drop = 0;
  if (i2 > 0 && w[n - 1] - w[i2] <= tau_id)
  {
    keep[i2] = 0;
    *end_drop = i2;
  }
  return keep;
}

// A CELL COUNT n formed in double, held by the int32 of SubStretches.n_cells (P3B-R55 (1)):
// n itself when 1 < n <= INT32_MAX, 1 at the least; a count that the int32 cannot hold (or
// NaN) is the named stop text(n), never a conversion out of range.
template <typename Text>
std::int32_t HeldCells(double n, Text &&text)
{
  if (!(n <= static_cast<double>(std::numeric_limits<std::int32_t>::max())))
  {
    throw std::runtime_error(text(n));
  }
  return (n > 1.0) ? static_cast<std::int32_t>(n) : 1;
}

}  // namespace

double StationTolerance(const StationParams &p)
{
  return p.t;
}

std::int32_t StationCells(double v, double l, const StationParams &p)
{
  return HeldCells(std::ceil(4.0 * v * l / StationTolerance(p) - 1e-12),
                   [&](double n)
                   {
                     return fmt::format("identification v2: the t-rule's cell count {:.6e} "
                                        "of a sub-stretch is beyond int32 (rate {:.6e}, l "
                                        "{:.6e}, t {:.6e})",
                                        n, v, l, StationTolerance(p));
                   });
}

double NarrowTolerance(const StationParams &p, double c, double d)
{
  return std::min(StationTolerance(p), kNarrowEps * d / c);
}

std::int32_t NarrowCells(const NarrowWidth &w, double c, double l, const StationParams &p)
{
  // A width zero to the stage's rounding closes (P3B-R55 (1), erratum E16): d_min within
  // tau_id, the exact filter's tolerance that merges two crossings of a station's line. A
  // d_min not finite (a NaN or infinite width, rate or length) is a named stop (MINORS-OWED
  // 80): neither closed nor given a count.
  const double d_min = w.d - 0.5 * std::abs(w.rate) * l;
  if (!std::isfinite(d_min))
  {
    throw std::runtime_error(fmt::format("identification v2: the narrow width's d_min "
                                         "{:.6e} of a sub-stretch is not finite (d {:.6e}, "
                                         "rate {:.6e}, l {:.6e}, c {})",
                                         d_min, w.d, w.rate, l, c));
  }
  if (d_min <= p.tau_id)
  {
    return 0;
  }
  return HeldCells(
      std::ceil(4.0 * std::abs(w.rate) * l / NarrowTolerance(p, c, d_min) - 1e-12),
      [&](double n)
      {
        return fmt::format("identification v2: the narrow width's cell count {:.6e} of a "
                           "sub-stretch is beyond int32 (rate {:.6e}, l {:.6e}, d_min "
                           "{:.6e}, c {})",
                           n, w.rate, l, d_min, c);
      });
}

std::vector<double> CellBounds(double s_ev0, double s_ev1, std::int32_t n)
{
  const auto m = static_cast<std::size_t>(std::max<std::int32_t>(n, 1));
  std::vector<double> b(m + 1);
  for (std::size_t k = 0; k <= m; k++)
  {
    b[k] = s_ev0 + (s_ev1 - s_ev0) * static_cast<double>(k) / static_cast<double>(m);
  }
  b.front() = s_ev0;
  b.back() = s_ev1;
  return b;
}

std::vector<StretchPiece> StretchPieces(const KeptPolyline &kept, double xi0, double xi1,
                                        double tau_id)
{
  // A cut: its unwrapped position w, the s a piece ends at there, the s the next one begins
  // at (0 after a loop's closing node) and its kept node (-1 at the stretch's two ends).
  struct Cut
  {
    double w, s_end, s_begin;
    std::int32_t node;
  };
  const std::size_t m = kept.length.size();
  const double L = kept.s.back();
  const bool wrap = kept.loop && xi0 >= xi1;
  const double w1 = wrap ? xi1 + L : xi1;
  std::vector<Cut> cut = {{xi0, xi0, xi0, -1}};
  for (int pass = 0; pass < (wrap ? 2 : 1); pass++)
  {
    for (std::size_t k = (pass == 0) ? 0 : 1; k <= m; k++)
    {
      const double w = kept.s[k] + ((pass == 0) ? 0.0 : L);
      const bool closing = kept.loop && k == m;
      if (w > xi0 && w < w1)
      {
        cut.push_back({w, kept.s[k], closing ? 0.0 : kept.s[k],
                       closing ? 0 : static_cast<std::int32_t>(k)});
      }
    }
  }
  cut.push_back({w1, (wrap && xi1 == 0.0) ? L : xi1, 0.0, -1});
  const std::size_t nc = cut.size();
  std::vector<double> w(nc);
  std::transform(cut.begin(), cut.end(), w.begin(), [](const Cut &x) { return x.w; });
  std::size_t i2 = 0;
  const std::vector<char> keep = KeptCuts(w, tau_id, &i2);
  // A dropped closing node hands its wrap to the cut that stays for it (the end, or the cut
  // before it): no piece straddles the canonical start.
  for (std::size_t i = 1; i + 1 < nc; i++)
  {
    if (!keep[i] && cut[i].s_begin != cut[i].s_end)
    {
      std::size_t j = i;
      while (j > 0 && !keep[j])
      {
        j--;
      }
      if (i == i2)
      {
        cut[nc - 1].s_end = L;
      }
      else
      {
        cut[j].s_begin = 0.0;
      }
    }
  }
  std::vector<StretchPiece> out;
  for (std::size_t i = 1, prev = 0; i < nc; i++)
  {
    if (!keep[i])
    {
      continue;
    }
    StretchPiece pc;
    pc.s0 = cut[prev].s_begin;
    pc.s1 = cut[i].s_end;
    pc.node0 = cut[prev].node;
    pc.node1 = cut[i].node;
    pc.kind0 = (pc.node0 >= 0) ? kEventKeptNode : kEventStretchEnd;
    pc.kind1 = (pc.node1 >= 0) ? kEventKeptNode : kEventStretchEnd;
    const double mid = 0.5 * (pc.s0 + pc.s1);
    const auto it = std::upper_bound(kept.s.begin(), kept.s.begin() + m, mid);
    pc.seg =
        static_cast<std::int32_t>(std::max<std::ptrdiff_t>(it - kept.s.begin() - 1, 0));
    out.push_back(pc);
    prev = i;
  }
  return out;
}

PieceFrame PieceFrameOf(const KeptPolyline &kept, const std::vector<Point3> &n_metal,
                        const StretchPiece &piece)
{
  const std::size_t k = static_cast<std::size_t>(piece.seg);
  const Point3 &p = kept.x[k], &q = kept.x[(k + 1) % kept.x.size()];
  const double len = kept.length[k], t = piece.s0 - kept.s[k];
  PieceFrame f;
  for (int i = 0; i < 3; i++)
  {
    f.u[i] = (len > 0.0) ? (q[i] - p[i]) / len : 0.0;
    f.A[i] = p[i] + t * f.u[i];
  }
  const Point3 &m = n_metal[k];
  const double mu = Dot(m, f.u);
  f.n_m = {m[0] - mu * f.u[0], m[1] - mu * f.u[1], m[2] - mu * f.u[2]};
  const double nn = std::sqrt(Dot(f.n_m, f.n_m));
  f.n_m = (nn > 0.0) ? Point3{f.n_m[0] / nn, f.n_m[1] / nn, f.n_m[2] / nn} : Point3{};
  f.n_z = Cross(f.u, f.n_m);
  f.L = piece.s1 - piece.s0;
  return f;
}

void MetalEvents(const PieceFrame &f, std::span<const std::array<Point3, 2>> edge, double a,
                 std::vector<StationEvent> &out)
{
  const auto add = [&](double e, std::uint8_t kind)
  {
    if (e > 0.0 && e < f.L)
    {
      out.push_back({e, kind});
    }
  };
  for (const auto &[P, Q] : edge)
  {
    const Point3 dP = Minus(P, f.A), dQ = Minus(Q, f.A);
    const double xP = Dot(dP, f.n_m), xQ = Dot(dQ, f.n_m), eP = Dot(dP, f.u),
                 eQ = Dot(dQ, f.u);
    for (const auto &[x, e] : {std::pair{xP, eP}, std::pair{xQ, eQ}})
    {
      if (std::abs(x) <= a)
      {
        add(e, kEventMetalNode);
      }
    }
    for (const double c : {-a, a})
    {
      if ((xP - c) * (xQ - c) < 0.0)
      {
        add(eP + (c - xP) / (xQ - xP) * (eQ - eP), kEventMetalBox);
      }
    }
  }
}

void DielEvents(const PieceFrame &f, std::span<const std::array<Point3, 2>> seg, double a,
                std::vector<StationEvent> &out)
{
  for (const auto &[P0, Q0] : seg)
  {
    const Point3 dP = Minus(P0, f.A), dQ = Minus(Q0, f.A);
    // (along, across, height) of the two ends.
    const Point3 P = {Dot(dP, f.u), Dot(dP, f.n_m), Dot(dP, f.n_z)},
                 Q = {Dot(dQ, f.u), Dot(dQ, f.n_m), Dot(dQ, f.n_z)};
    std::vector<StationEvent> ev;
    for (const Point3 &V : {P, Q})
    {
      if (std::abs(V[1]) <= a && std::abs(V[2]) <= a)
      {
        ev.push_back({V[0], kEventDielEnd});
      }
    }
    for (const auto &[ax, oth] : {std::pair{1, 2}, std::pair{2, 1}})
    {
      for (const double c : {-a, a})
      {
        if ((P[ax] - c) * (Q[ax] - c) < 0.0)
        {
          const double lam = (c - P[ax]) / (Q[ax] - P[ax]);
          if (std::abs(P[oth] + lam * (Q[oth] - P[oth])) <= a)
          {
            ev.push_back({P[0] + lam * (Q[0] - P[0]), kEventDielBox});
          }
        }
      }
    }
    std::copy_if(ev.begin(), ev.end(), std::back_inserter(out),
                 [&](const StationEvent &x) { return x.e > 0.0 && x.e < f.L; });
  }
}

std::vector<SubStretchSpan> PieceSubStretches(const StretchPiece &piece,
                                              std::vector<StationEvent> events,
                                              double tau_id)
{
  const double L = piece.s1 - piece.s0;
  std::sort(events.begin(), events.end(), [](const StationEvent &x, const StationEvent &y)
            { return (x.e != y.e) ? x.e < y.e : x.kind < y.kind; });
  events.insert(events.begin(), {0.0, piece.kind0});
  events.push_back({L, piece.kind1});
  const std::size_t n = events.size();
  std::vector<double> w(n);
  std::transform(events.begin(), events.end(), w.begin(),
                 [](const StationEvent &x) { return x.e; });
  std::size_t i2 = 0;
  const std::vector<char> keep = KeptCuts(w, tau_id, &i2);
  std::vector<SubStretchSpan> out;
  for (std::size_t i = 1, prev = 0; i < n; i++)
  {
    if (keep[i])
    {
      SubStretchSpan r;
      r.e0 = events[prev].e;
      r.e1 = events[i].e;
      r.s_ev0 = (prev == 0) ? piece.s0 : piece.s0 + r.e0;
      r.s_ev1 = (i + 1 == n) ? piece.s1 : piece.s0 + r.e1;
      r.kind0 = events[prev].kind;
      r.kind1 = events[i].kind;
      out.push_back(r);
      prev = i;
    }
  }
  return out;
}

namespace
{

// The first metal triangle of the sheet holding the point (e, x) of the piece's frame, seen
// along n_z (the closed test of the three orientations; a triangle of no area holds
// nothing); -1 for none.
std::int64_t MetalTriangleAt(const SheetMetal &sheet, const PieceFrame &f, double e,
                             double x)
{
  for (std::size_t t = 0; t < sheet.tri.size(); t++)
  {
    std::array<std::array<double, 2>, 3> v;
    for (int i = 0; i < 3; i++)
    {
      const Point3 d = Minus(sheet.tri[t][i], f.A);
      v[i] = {Dot(d, f.u) - e, Dot(d, f.n_m) - x};
    }
    double o[3], area = 0.0;
    for (int i = 0; i < 3; i++)
    {
      const auto &p = v[i], &q = v[(i + 1) % 3];
      o[i] = p[0] * q[1] - p[1] * q[0];
      area += o[i];
    }
    if (area != 0.0 && ((o[0] >= 0.0 && o[1] >= 0.0 && o[2] >= 0.0) ||
                        (o[0] <= 0.0 && o[1] <= 0.0 && o[2] <= 0.0)))
    {
      return static_cast<std::int64_t>(t);
    }
  }
  return -1;
}

// A crossing of a station's normal line: its x and the crossed edge's rate.
struct Crossing
{
  double x, rate;
};

}  // namespace

std::vector<MetalInterval> SheetIntervals(const SheetMetal &sheet, const PieceFrame &f,
                                          double e, double a, bool own, double tau_id)
{
  // The crossings of the normal line with the sheet's metal edges.
  std::vector<Crossing> cr;
  for (const auto &[P, Q] : sheet.edge)
  {
    const Point3 dP = Minus(P, f.A), dQ = Minus(Q, f.A);
    const double eP = Dot(dP, f.u), eQ = Dot(dQ, f.u);
    if (eP == eQ || (eP - e) * (eQ - e) > 0.0)
    {
      continue;
    }
    const double xP = Dot(dP, f.n_m), xQ = Dot(dQ, f.n_m);
    const double x = xP + (e - eP) / (eQ - eP) * (xQ - xP);
    if (x >= -a && x <= a)
    {
      const bool edge0 = own && std::abs(x) <= tau_id;
      cr.push_back({edge0 ? 0.0 : x, edge0 ? 0.0 : (xQ - xP) / (eQ - eP)});
    }
  }
  std::sort(cr.begin(), cr.end(), [](const Crossing &p, const Crossing &q)
            { return (p.x != q.x) ? p.x < q.x : p.rate < q.rate; });
  // The cuts: the box's ends (rate 0) and the crossings, two within tau_id one.
  std::vector<Crossing> cut = {{-a, 0.0}};
  for (const Crossing &c : cr)
  {
    if (c.x - cut.back().x > tau_id)
    {
      cut.push_back(c);
    }
    else if (cut.size() > 1 && std::abs(c.rate) > std::abs(cut.back().rate))
    {
      cut.back().rate = c.rate;
    }
  }
  if (cut.size() > 1 && a - cut.back().x <= tau_id)
  {
    cut.pop_back();
  }
  cut.push_back({a, 0.0});
  std::vector<MetalInterval> out;
  for (std::size_t k = 0; k + 1 < cut.size(); k++)
  {
    const std::int64_t t = MetalTriangleAt(sheet, f, e, 0.5 * (cut[k].x + cut[k + 1].x));
    if (t >= 0)
    {
      MetalInterval m;
      m.law = sheet.law[t];
      m.conductor = sheet.conductor[t];
      m.x_lo = cut[k].x;
      m.x_hi = cut[k + 1].x;
      m.rate_lo = cut[k].rate;
      m.rate_hi = cut[k + 1].rate;
      out.push_back(m);
    }
  }
  return out;
}

std::array<NarrowWidth, 2> NarrowWidths(std::span<const MetalInterval> metal, double a)
{
  std::array<NarrowWidth, 2> w;
  for (const MetalInterval &m : metal)
  {
    if (m.sheet == 0 && m.x_hi < 0.0 && m.x_hi > -a && (!w[0].present || -m.x_hi < w[0].d))
    {
      w[0] = {true, -m.x_hi, -m.rate_hi};
    }
    if (m.sheet == 0 && m.x_lo == 0.0 && m.x_hi < a && !w[1].present)
    {
      w[1] = {true, m.x_hi, m.rate_hi};
    }
  }
  return w;
}

namespace
{

// The edges of the wall faces ids, each once, its ends in lexicographic order (the
// recorder's unique edges of the kept faces, _face_edges; welded corners: a shared edge is
// bit-equal).
std::vector<std::array<Point3, 2>> FaceEdges(std::span<const WallFace> faces,
                                             std::span<const std::int32_t> ids)
{
  std::vector<std::array<Point3, 2>> e;
  for (const std::int32_t i : ids)
  {
    const std::array<Point3, 3> &c = faces[i].corner;
    for (int k = 0; k < 3; k++)
    {
      const auto [lo, hi] = std::minmax(c[k], c[(k + 1) % 3]);
      e.push_back({lo, hi});
    }
  }
  std::sort(e.begin(), e.end());
  e.erase(std::unique(e.begin(), e.end()), e.end());
  return e;
}

}  // namespace

std::vector<SubStretchReading> ReadPiece(const StretchPiece &piece, const PieceFrame &f,
                                         const SheetMetal &own, const SheetMetal *facing,
                                         std::span<const std::array<Point3, 2>> diel,
                                         std::span<const WallFace> faces,
                                         std::span<const std::int32_t> ids,
                                         const StationParams &p)
{
  std::vector<StationEvent> ev;
  MetalEvents(f, own.edge, p.a, ev);
  if (facing)
  {
    MetalEvents(f, facing->edge, p.a, ev);
  }
  DielEvents(f, diel, p.a, ev);
  DielEvents(f, FaceEdges(faces, ids), p.a, ev);
  WallBoxLineEvents(faces, ids, f, f.L, p.a, ev);
  std::vector<SubStretchReading> out;
  for (const SubStretchSpan &span : PieceSubStretches(piece, std::move(ev), p.tau_id))
  {
    SubStretchReading r;
    r.span = span;
    const double em = 0.5 * (span.e0 + span.e1);
    r.metal = SheetIntervals(own, f, em, p.a, true, p.tau_id);
    const auto at0 = std::find_if(r.metal.begin(), r.metal.end(),
                                  [](const MetalInterval &m) { return m.x_lo == 0.0; });
    r.own_conductor = (at0 != r.metal.end()) ? at0->conductor : kConductorNone;
    if (facing)
    {
      for (MetalInterval m : SheetIntervals(*facing, f, em, p.a, false, p.tau_id))
      {
        m.sheet = 1;
        r.metal.push_back(m);
      }
    }
    for (MetalInterval &m : r.metal)
    {
      const bool same = m.conductor == r.own_conductor;
      m.relation = static_cast<std::uint8_t>(same ? kRelationSame : kRelationOther);
      r.v = std::max({r.v, std::abs(m.rate_lo), std::abs(m.rate_hi)});
    }
    r.wall = ReadWalls(faces, ids, f, span.e0, span.e1, p.a, p.tau_id);
    for (const std::array<double, 4> &w : r.wall.rate)
    {
      for (const double x : w)
      {
        r.v = std::max(r.v, std::abs(x));
      }
    }
    r.n_cells = StationCells(r.v, span.s_ev1 - span.s_ev0, p);
    out.push_back(std::move(r));
  }
  return out;
}

StationSheets StationSheetsOf(std::span<const std::array<double, 2>> extent, double z0,
                              double R, double link)
{
  StationSheets out;
  out.z_facing = std::numeric_limits<double>::quiet_NaN();
  for (std::size_t k = 0; k < extent.size() && out.own < 0; k++)
  {
    if (z0 >= extent[k][0] - link && z0 <= extent[k][1] + link)
    {
      out.own = static_cast<std::int32_t>(k);
    }
  }
  double best = 0.0;
  for (std::size_t k = 0; k < extent.size(); k++)
  {
    const double z = (z0 < extent[k][0]) ? extent[k][0] : extent[k][1];
    const double gap = std::abs(z - z0);
    if (static_cast<std::int32_t>(k) == out.own || !(gap > 0.0 && gap <= kModelCutR * R))
    {
      continue;
    }
    if (out.facing < 0 || gap < best || (gap == best && z < out.z_facing))
    {
      out.facing = static_cast<std::int32_t>(k);
      out.z_facing = z;
      best = gap;
    }
  }
  return out;
}

SheetMetal SheetMetalNear(const KeptIndex &index, const std::vector<KeptPolyline> &kept,
                          const std::map<int, BoundaryMaterial> &materials,
                          const PieceFrame &f, double a, std::int32_t layer)
{
  SheetMetal out;
  if (layer < 0)
  {
    return out;
  }
  const double bx = f.A[0] + f.L * f.u[0], by = f.A[1] + f.L * f.u[1];
  MetalInBoxQuery q{std::min(f.A[0], bx) - a,
                    std::max(f.A[0], bx) + a,
                    std::min(f.A[1], by) - a,
                    std::max(f.A[1], by) + a,
                    {layer}};
  const MetalInBox box = QueryMetalInBox(index, q);
  for (std::size_t i = 0; i < box.kept_chain.size(); i++)
  {
    const KeptPolyline &kp = kept[box.kept_chain[i]];
    const std::size_t k = static_cast<std::size_t>(box.kept_seg[i]);
    out.edge.push_back({kp.x[k], kp.x[(k + 1) % kp.x.size()]});
  }
  const EdgeClassification &ec = *index.classification;
  for (std::size_t i = 0; i < box.triangle.size(); i++)
  {
    const std::size_t t = static_cast<std::size_t>(box.triangle[i]);
    const auto &v = ec.triangle[t];
    out.tri.push_back({ec.node[v[0]], ec.node[v[1]], ec.node[v[2]]});
    out.conductor.push_back(box.conductor[i]);
    const auto m = materials.find(ec.triangle_attribute[t]);
    out.law.push_back((m == materials.end()) ? kLawPec : m->second.law);
  }
  return out;
}

void StationImages(const ImageSet &images, std::int32_t n_items,
                   std::span<const std::size_t> segs, const Point3 &x, const PieceFrame &f,
                   double a, std::vector<ImageEntry> &out)
{
  for (const std::size_t i : segs)
  {
    const std::int32_t img = images.seg_owner[i] - n_items;
    const std::int8_t parity = (img >= 0) ? images.parity[img] : std::int8_t{0};
    const Point3 P = Minus(images.seg_a[i], x), Q = Minus(images.seg_b[i], x);
    const double dp = Dot(P, f.u), dq = Dot(Q, f.u);
    if (parity == 0 || (dp < 0.0) == (dq < 0.0))
    {
      continue;
    }
    const double lam = dp / (dp - dq);
    const Point3 C{P[0] + lam * (Q[0] - P[0]), P[1] + lam * (Q[1] - P[1]),
                   P[2] + lam * (Q[2] - P[2])};
    const double cx = Dot(C, f.n_m), ch = Dot(C, f.n_z);
    if (std::abs(cx) <= a && std::abs(ch) <= a)
    {
      out.push_back({cx, ch, parity});
    }
  }
}

namespace
{

// A face's section by the plane through P normal to u (the recorder's _traces): its two
// edge crossings (x, h) along (n_m, n_z), or none when every corner lies on one side (a
// corner on the plane on its + side).
bool FaceSection(const WallFace &face, const PieceFrame &f, const Point3 &P,
                 std::array<double, 4> &xh)
{
  constexpr std::array<std::array<int, 2>, 3> edges = {{{0, 1}, {1, 2}, {2, 0}}};
  std::array<Point3, 3> V;
  std::array<double, 3> d;
  for (int k = 0; k < 3; k++)
  {
    V[k] = Minus(face.corner[k], P);
    d[k] = Dot(V[k], f.u);
  }
  int n = 0;
  for (const auto &[i, j] : edges)
  {
    if ((d[i] >= 0.0) != (d[j] >= 0.0))
    {
      const double t = d[i] / (d[i] - d[j]);
      const Point3 Q = {V[i][0] + t * (V[j][0] - V[i][0]),
                        V[i][1] + t * (V[j][1] - V[i][1]),
                        V[i][2] + t * (V[j][2] - V[i][2])};
      xh[2 * n] = Dot(Q, f.n_m);
      xh[2 * n + 1] = Dot(Q, f.n_z);
      n++;
    }
  }
  return n == 2;
}

// The recorder's _clip: the segment (x0, h0) -> (x1, h1) clipped to abs(x), abs(h) <= a;
// false when empty, its parameter span within tau_id or its length within tau_id max(1,
// |end|) (a point); its ends then ordered h0 < h1 (x0 < x1 at equal h within tau_id).
bool ClipTrace(std::array<double, 4> &s, double a, double tau)
{
  const double dx = s[2] - s[0], dh = s[3] - s[1];
  const std::array<std::array<double, 2>, 4> pq = {
      {{-dx, s[0] + a}, {dx, a - s[0]}, {-dh, s[1] + a}, {dh, a - s[1]}}};
  double t0 = 0.0, t1 = 1.0;
  for (const auto &[p, q] : pq)
  {
    if (p == 0.0 && q < 0.0)
    {
      return false;
    }
    if (p != 0.0)
    {
      if (p < 0.0)
      {
        t0 = std::max(t0, q / p);
      }
      else
      {
        t1 = std::min(t1, q / p);
      }
    }
  }
  if (!(t1 - t0 > tau))
  {
    return false;
  }
  std::array<double, 4> c = {s[0] + t0 * dx, s[1] + t0 * dh, s[0] + t1 * dx,
                             s[1] + t1 * dh};
  const double big =
      std::max({1.0, std::abs(c[0]), std::abs(c[1]), std::abs(c[2]), std::abs(c[3])});
  if (std::hypot(c[2] - c[0], c[3] - c[1]) <= tau * big)
  {
    return false;
  }
  if (c[3] < c[1] - tau || (std::abs(c[3] - c[1]) <= tau && c[2] < c[0]))
  {
    c = {c[2], c[3], c[0], c[1]};
  }
  s = c;
  return true;
}

// A clipped trace before the merge: its ends, unit direction (dx, dh), the direction's
// angle, the line's offset dx h0 - dh x0, its face's interface and the face.
struct RawTrace
{
  std::array<double, 4> seg;
  double dx = 0.0, dh = 0.0, angle = 0.0, offset = 0.0;
  std::int64_t interface = 0;
  std::int32_t face = 0;
};

// Consecutive sorted traces of one line: one interface, the angles and offsets within
// tau_id (the later offset's max(1, |offset|)).
bool OneLine(const RawTrace &p, const RawTrace &q, double tau)
{
  return p.interface == q.interface && std::abs(q.angle - p.angle) <= tau &&
         std::abs(q.offset - p.offset) <= tau * std::max(1.0, std::abs(q.offset));
}

// One line's traces T[g0, g1) merged where their intervals along the line of T[g0] touch
// within tau_id (the recorder's sweep in the order of their lower ends), appended to out.
void MergeLine(const std::vector<RawTrace> &T, std::size_t g0, std::size_t g1, double tau,
               std::vector<WallTrace> &out)
{
  const RawTrace &r = T[g0];
  const auto along = [&r](double x, double h)
  { return (x - r.seg[0]) * r.dx + (h - r.seg[1]) * r.dh; };
  struct Span
  {
    double lo, hi;
    std::size_t k;
  };
  std::vector<Span> t;
  for (std::size_t k = g0; k < g1; k++)
  {
    const double p = along(T[k].seg[0], T[k].seg[1]), q = along(T[k].seg[2], T[k].seg[3]);
    t.push_back({std::min(p, q), std::max(p, q), k});
  }
  std::stable_sort(t.begin(), t.end(),
                   [](const Span &u, const Span &v) { return u.lo < v.lo; });
  double lo = t[0].lo, hi = t[0].hi;
  std::vector<std::int32_t> face = {T[t[0].k].face};
  const auto emit = [&]
  {
    out.push_back({{r.seg[0] + lo * r.dx, r.seg[1] + lo * r.dh, r.seg[0] + hi * r.dx,
                    r.seg[1] + hi * r.dh},
                   face});
  };
  for (std::size_t m = 1; m < t.size(); m++)
  {
    if (t[m].lo <= hi + tau)
    {
      hi = std::max(hi, t[m].hi);
      face.push_back(T[t[m].k].face);
      continue;
    }
    emit();
    lo = t[m].lo;
    hi = t[m].hi;
    face = {T[t[m].k].face};
  }
  emit();
}

// The recorder's _bent: the pairs of merged traces of one interface with ends within tau_id
// max(1, the largest |end|) of each other.
std::int64_t BentPairs(const std::vector<WallTrace> &w, std::span<const WallFace> faces,
                       double tau)
{
  double big = 1.0;
  for (const WallTrace &s : w)
  {
    for (const double v : s.seg)
    {
      big = std::max(big, std::abs(v));
    }
  }
  const auto touch = [&](const std::array<double, 4> &p, const std::array<double, 4> &q)
  {
    double d = std::numeric_limits<double>::infinity();
    for (int i = 0; i < 4; i += 2)
    {
      for (int j = 0; j < 4; j += 2)
      {
        d = std::min(d, std::hypot(p[i] - q[j], p[i + 1] - q[j + 1]));
      }
    }
    return d <= tau * big;
  };
  std::int64_t bent = 0;
  for (std::size_t i = 0; i < w.size(); i++)
  {
    for (std::size_t j = i + 1; j < w.size(); j++)
    {
      bent += faces[w[i].face[0]].interface == faces[w[j].face[0]].interface &&
              touch(w[i].seg, w[j].seg);
    }
  }
  return bent;
}

}  // namespace

WallTraces WallTracesAt(std::span<const WallFace> faces, std::span<const std::int32_t> ids,
                        const PieceFrame &f, double e, double a, double tau_id)
{
  const Point3 P = {f.A[0] + e * f.u[0], f.A[1] + e * f.u[1], f.A[2] + e * f.u[2]};
  std::vector<RawTrace> T;
  for (const std::int32_t id : ids)
  {
    std::array<double, 4> s;
    if (!FaceSection(faces[id], f, P, s) || !ClipTrace(s, a, tau_id))
    {
      continue;
    }
    const double len = std::hypot(s[2] - s[0], s[3] - s[1]);
    const double dx = (s[2] - s[0]) / len, dh = (s[3] - s[1]) / len;
    T.push_back(
        {s, dx, dh, std::atan2(dh, dx), dx * s[1] - dh * s[0], faces[id].interface, id});
  }
  // The recorder's lexsort: by (interface, angle, offset), stable.
  std::stable_sort(T.begin(), T.end(),
                   [](const RawTrace &p, const RawTrace &q)
                   {
                     return std::tie(p.interface, p.angle, p.offset) <
                            std::tie(q.interface, q.angle, q.offset);
                   });
  WallTraces out;
  for (std::size_t g0 = 0; g0 < T.size();)
  {
    std::size_t g1 = g0 + 1;
    while (g1 < T.size() && OneLine(T[g1 - 1], T[g1], tau_id))
    {
      g1++;
    }
    MergeLine(T, g0, g1, tau_id, out.trace);
    g0 = g1;
  }
  out.bent = BentPairs(out.trace, faces, tau_id);
  return out;
}

namespace
{

// The welded node of a gathered corner p (P1's weld: the nodes sorted by position, each
// class at its smallest copy): the node at p, else the nearest within tol (the lower id on
// a tie), else -1.
std::int64_t WeldedNodeOf(const std::vector<Point3> &node, const Point3 &p, double tol)
{
  const auto less = [](const Point3 &u, const Point3 &v)
  { return std::tie(u[0], u[1], u[2]) < std::tie(v[0], v[1], v[2]); };
  const auto it = std::lower_bound(node.begin(), node.end(), p, less);
  if (it != node.end() && *it == p)
  {
    return it - node.begin();
  }
  constexpr double inf = std::numeric_limits<double>::infinity();
  std::int64_t best = -1;
  double best_d2 = tol * tol;
  const Point3 from = {p[0] - tol, -inf, -inf};
  for (auto q = std::lower_bound(node.begin(), node.end(), from, less);
       q != node.end() && (*q)[0] <= p[0] + tol; ++q)
  {
    const Point3 d = Minus(*q, p);
    const double d2 = Dot(d, d);
    if (d2 <= tol * tol && (best < 0 || d2 < best_d2))
    {
      best = q - node.begin();
      best_d2 = d2;
    }
  }
  return best;
}

// Ruling P3B-R36 (B) on sorted principal values: +1 when e1 is the lower (every value at
// most e0's, one strictly lower), -1 when e0 is, 0 when they cross (equal: no wall).
int LowerSide(const std::array<double, 3> &e0, const std::array<double, 3> &e1)
{
  bool le01 = true, le10 = true;
  for (int k = 0; k < 3; k++)
  {
    le01 = le01 && e0[k] <= e1[k];
    le10 = le10 && e1[k] <= e0[k];
  }
  return le10 ? 1 : (le01 ? -1 : 0);
}

// One gathered copy of a wall candidate: its welded triple sorted (v) and in its winding
// (w), whether it is tagged, and the materials of element[0] and element[1].
struct WallCopy
{
  std::array<std::int64_t, 3> v, w;
  bool tagged;
  int m0, m1;
};

// P1's kept set (DropUntagged; the merge): no METAL boundary triangle on the copy's
// triple, and an untagged copy on no boundary triangle's triple at all.
bool KeptWallCopy(const WallCopy &w, const EdgeClassification &c)
{
  const auto [lo, hi] = std::equal_range(c.triangle.begin(), c.triangle.end(), w.v);
  for (auto t = lo; t != hi; ++t)
  {
    if (!w.tagged || (c.triangle_kind[t - c.triangle.begin()] & kKindMetal))
    {
      return false;
    }
  }
  return true;
}

// On no layer (LayerOfZRange) and within a of a layer's extent in z.
bool OffLayerNear(const std::array<std::int64_t, 3> &v, const EdgeClassification &c,
                  std::span<const std::array<double, 2>> extent, double a, double tau_id,
                  double link)
{
  const double z0 = c.node[v[0]][2], z1 = c.node[v[1]][2], z2 = c.node[v[2]][2];
  const double lo = std::min({z0, z1, z2}), hi = std::max({z0, z1, z2});
  if (LayerOfZRange(lo, hi, extent, tau_id, link) >= 0)
  {
    return false;
  }
  return std::any_of(extent.begin(), extent.end(), [&](const std::array<double, 2> &e)
                     { return hi >= e[0] - a && lo <= e[1] + a; });
}

// The wall candidates among the gathered copies (BuildWallFaces' first half), sorted by
// (triple, materials, winding); unmatched counts the copies with a corner of no weld.
std::vector<WallCopy> WallCopies(const BoundaryTriangles &g, const EdgeClassification &c,
                                 std::span<const std::array<double, 2>> extent, double a,
                                 double tau_id, double link, std::int64_t &unmatched)
{
  std::vector<WallCopy> out;
  for (std::size_t t = 0; t < g.kind.size(); t++)
  {
    WallCopy w = {{}, {}, g.kind[t] == 0, g.material[2 * t], g.material[2 * t + 1]};
    if ((!w.tagged && g.kind[t] != kKindUntagged) || w.m0 < 0 || w.m1 < 0 || w.m0 == w.m1)
    {
      continue;
    }
    for (int i = 0; i < 3; i++)
    {
      const double *x = &g.xyz[9 * t + 3 * i];
      w.w[i] = WeldedNodeOf(c.node, {x[0], x[1], x[2]}, tau_id);
    }
    w.v = w.w;
    std::sort(w.v.begin(), w.v.end());
    unmatched += (w.v[0] < 0);
    if (w.v[0] >= 0 && w.v[0] != w.v[1] && w.v[1] != w.v[2] && KeptWallCopy(w, c) &&
        OffLayerNear(w.v, c, extent, a, tau_id, link))
    {
      out.push_back(w);
    }
  }
  std::sort(out.begin(), out.end(),
            [](const WallCopy &p, const WallCopy &q)
            {
              return std::tie(p.v, p.m0, p.m1, p.w, p.tagged) <
                     std::tie(q.v, q.m0, q.m1, q.w, q.tagged);
            });
  return out;
}

// A face's low side along its normal n from its copies (one triple): 0 when the pair
// crosses (R36 (B)) or when copies disagree, each counted; else the side every copy reads,
// its winding's normal against n (P1's pack winds a tagged copy out of element[0] as an
// untagged one: ruling P3B-R45).
std::int8_t WallSideOf(std::span<const WallCopy> group, const EdgeClassification &c,
                       const Point3 &n, std::span<const std::array<double, 3>> eps,
                       WallFaceSet &out)
{
  int side = 0;
  for (const WallCopy &w : group)
  {
    const int s = LowerSide(eps[w.m0], eps[w.m1]);
    const Point3 &p = c.node[w.w[0]];
    const double turn = Dot(Cross(Minus(c.node[w.w[1]], p), Minus(c.node[w.w[2]], p)), n);
    const int s_n = (turn > 0.0) ? s : -s;
    if (s == 0 || (side != 0 && s_n != side))
    {
      (s == 0 ? out.crossing : out.copies_differ)++;
      return 0;
    }
    side = s_n;
  }
  return static_cast<std::int8_t>(side);
}

}  // namespace

WallFaceSet BuildWallFaces(const BoundaryTriangles &gathered,
                           const EdgeClassification &classification,
                           std::span<const std::array<double, 2>> extent, double a,
                           double tau_id, double link, double tau,
                           const std::function<std::array<double, 3>(int)> &permittivity)
{
  const EdgeClassification &c = classification;
  WallFaceSet out;
  const std::vector<WallCopy> copies =
      WallCopies(gathered, c, extent, a, tau_id, link, out.unmatched);
  std::vector<std::array<double, 3>> eps;  // sorted principal values, by material
  std::vector<bool> have;
  for (const WallCopy &w : copies)
  {
    for (const int m : {w.m0, w.m1})
    {
      eps.resize(std::max<std::size_t>(eps.size(), m + 1));
      have.resize(eps.size(), false);
      if (!have[m])
      {
        eps[m] = permittivity(m);
        std::sort(eps[m].begin(), eps[m].end());
        have[m] = true;
      }
    }
  }
  std::vector<std::array<int, 2>> pair;  // each face's two materials
  for (std::size_t g0 = 0, g1 = 0; g0 < copies.size(); g0 = g1)
  {
    for (g1 = g0 + 1; g1 < copies.size() && copies[g1].v == copies[g0].v;)
    {
      g1++;
    }
    const WallCopy &w0 = copies[g0];
    WallFace f;
    for (int i = 0; i < 3; i++)
    {
      f.corner[i] = c.node[w0.v[i]];
    }
    const Point3 n =
        Cross(Minus(f.corner[1], f.corner[0]), Minus(f.corner[2], f.corner[0]));
    const double len = std::sqrt(Dot(n, n));
    if (eps[w0.m0] == eps[w0.m1] || !(len > 0.0))
    {
      (eps[w0.m0] == eps[w0.m1] ? out.equal : out.zero_area)++;
      continue;
    }
    f.normal = {n[0] / len, n[1] / len, n[2] / len};
    f.low_side = WallSideOf({copies.data() + g0, g1 - g0}, c, n, eps, out);
    out.face.push_back(f);
    pair.push_back({w0.m0, w0.m1});
  }
  // The interface: the unordered pair of permittivity classes (the distinct sorted values
  // in their order; wording W-c6-10).
  std::map<std::array<double, 3>, std::int64_t> cls;
  for (const auto &[m0, m1] : pair)
  {
    cls.emplace(eps[m0], 0);
    cls.emplace(eps[m1], 0);
  }
  std::int64_t next = 0;
  for (auto &[e, id] : cls)
  {
    id = next++;
  }
  constexpr double inf = std::numeric_limits<double>::infinity();
  std::array<double, 4> box = {inf, inf, -inf, -inf};  // the plan extent: lo x, y, hi x, y
  for (std::size_t i = 0; i < out.face.size(); i++)
  {
    const std::int64_t p = cls[eps[pair[i][0]]], q = cls[eps[pair[i][1]]];
    out.face[i].interface = (std::min(p, q) << 32) | std::max(p, q);
    for (const Point3 &x : out.face[i].corner)
    {
      box = {std::min(box[0], x[0]), std::min(box[1], x[1]), std::max(box[2], x[0]),
             std::max(box[3], x[1])};
    }
  }
  // ON THE OUTLINE: every corner within tau of ONE of the extent's four lines (one axis,
  // one side; the code review's MINOR-5: a face spanning two opposite lines is not).
  const auto on_line = [&](const WallFace &f, int line)
  {
    return std::all_of(f.corner.begin(), f.corner.end(), [&](const Point3 &x)
                       { return std::abs(x[line % 2] - box[line]) <= tau; });
  };
  for (WallFace &f : out.face)
  {
    f.outline = on_line(f, 0) || on_line(f, 1) || on_line(f, 2) || on_line(f, 3);
  }
  return out;
}

namespace
{

// A trace's side along n_m and its flags (ReadWalls).
std::int8_t TraceSide(const WallTrace &t, std::span<const WallFace> faces, const Point3 &nm)
{
  int side = 2;  // none read yet
  for (const std::int32_t id : t.face)
  {
    const double c = Dot(faces[id].normal, nm);
    const int v =
        (std::abs(c) > kWallSideCos) ? faces[id].low_side * ((c > 0.0) - (c < 0.0)) : 0;
    side = (side == 2 || side == v) ? v : 0;
  }
  return static_cast<std::int8_t>((side == 2) ? 0 : side);
}

std::uint8_t TraceFlags(const WallTrace &t, std::span<const WallFace> faces)
{
  std::uint8_t flags = 0;
  for (const std::int32_t id : t.face)
  {
    flags |= faces[id].outline ? kStationWallOutline : kStationWallInside;
  }
  return flags;
}

// The trace of w nearest to seg by the sum of the ends' |differences| (the first on a tie).
const std::array<double, 4> &NearestTrace(const WallTraces &w,
                                          const std::array<double, 4> &seg)
{
  std::size_t best = 0;
  double best_d = std::numeric_limits<double>::infinity();
  for (std::size_t i = 0; i < w.trace.size(); i++)
  {
    double d = 0.0;
    for (int k = 0; k < 4; k++)
    {
      d += std::abs(w.trace[i].seg[k] - seg[k]);
    }
    if (d < best_d)
    {
      best = i;
      best_d = d;
    }
  }
  return w.trace[best].seg;
}

}  // namespace

WallReading ReadWalls(std::span<const WallFace> faces, std::span<const std::int32_t> ids,
                      const PieceFrame &f, double e0, double e1, double a, double tau_id)
{
  const double ell = e1 - e0, em = 0.5 * (e0 + e1);
  const WallTraces mid = WallTracesAt(faces, ids, f, em, a, tau_id),
                   lo = WallTracesAt(faces, ids, f, em - 0.25 * ell, a, tau_id),
                   hi = WallTracesAt(faces, ids, f, em + 0.25 * ell, a, tau_id);
  WallReading out;
  out.bent = mid.bent;
  out.curved = lo.trace.size() != mid.trace.size() || hi.trace.size() != mid.trace.size();
  out.rate.assign(mid.trace.size(), {0.0, 0.0, 0.0, 0.0});
  for (std::size_t i = 0; i < mid.trace.size(); i++)
  {
    const std::array<double, 4> &s = mid.trace[i].seg;
    out.seg.push_back(s);
    out.side.push_back(TraceSide(mid.trace[i], faces, f.n_m));
    out.flags.push_back(TraceFlags(mid.trace[i], faces));
    if (out.curved)
    {
      continue;
    }
    const std::array<double, 4> &p = NearestTrace(lo, s), &q = NearestTrace(hi, s);
    for (int k = 0; k < 4; k++)
    {
      out.rate[i][k] = (q[k] - p[k]) / (0.5 * ell);
      out.curved = out.curved || std::abs(s[k] - 0.5 * (p[k] + q[k])) >
                                     tau_id * std::max(1.0, std::abs(s[k]));
    }
  }
  if (out.curved)
  {
    out.rate.assign(mid.trace.size(), {0.0, 0.0, 0.0, 0.0});
  }
  return out;
}

void WallBoxLineEvents(std::span<const WallFace> faces, std::span<const std::int32_t> ids,
                       const PieceFrame &f, double L, double a,
                       std::vector<StationEvent> &out)
{
  for (const std::int32_t id : ids)
  {
    std::array<Point3, 3> V;  // (along, across, height) of the corners
    for (int i = 0; i < 3; i++)
    {
      const Point3 d = Minus(faces[id].corner[i], f.A);
      V[i] = {Dot(d, f.u), Dot(d, f.n_m), Dot(d, f.n_z)};
    }
    const Point3 e1 = Minus(V[1], V[0]), e2 = Minus(V[2], V[0]);
    const double det = e1[1] * e2[2] - e1[2] * e2[1];
    if (!(std::abs(det) > 1e-14 * std::max(1.0, Dot(e1, e1) * Dot(e2, e2))))
    {
      continue;  // edge-on in the normal plane
    }
    for (const double cx : {-a, a})
    {
      for (const double ch : {-a, a})
      {
        const double rx = cx - V[0][1], rh = ch - V[0][2];
        const double s1 = (rx * e2[2] - rh * e2[1]) / det,
                     s2 = (e1[1] * rh - e1[2] * rx) / det;
        const double e = V[0][0] + s1 * e1[0] + s2 * e2[0];
        if (s1 >= 0.0 && s2 >= 0.0 && s1 + s2 <= 1.0 && e > 0.0 && e < L)
        {
          out.push_back({e, kEventDielBox});
        }
      }
    }
  }
}

namespace
{

// A stretch of the lists: its kind and id, chain, [xi0, xi1] and the claims its cells may
// lie in (a home's; a 3D stretch's own claim alone).
struct Stretch
{
  std::uint8_t kind = kClaimKindT1;
  std::int32_t id = 0, chain = 0;
  double xi0 = 0.0, xi1 = 0.0;
  std::span<const std::int32_t> claim;
};

// A claim's [t0, t1] made a stretch as BuildSectionHomes makes a span: on a loop the whole
// loop (t1 - t0 >= L - tau_id) xi0 == xi1 = t0 mod L (Python's mod), or the wrap xi0 = t0 +
// L when t0 < 0.
std::array<double, 2> StretchOfClaim(const KeptPolyline &kp, double t0, double t1,
                                     double tau_id)
{
  const double L = kp.s.back();
  if (kp.loop && t1 - t0 >= L - tau_id)
  {
    const double m = std::fmod(t0, L);
    return {(m < 0.0) ? m + L : m, (m < 0.0) ? m + L : m};
  }
  return {(kp.loop && t0 < 0.0) ? t0 + L : t0, t1};
}

// The claim of ids (in (chain, t0_k) order) holding s: t0_k <= s < t1_k, the last claim
// closed; on a loop of length L also s - L and s + L (a claim's t0_k may be negative, a
// whole loop's t1_k above L); -1 when none.
std::int32_t ClaimAt(const ClaimSet &claims, std::span<const std::int32_t> ids, double s,
                     const KeptPolyline &kp)
{
  const double L = kp.s.back();
  for (const double q : {s, s - L, s + L})
  {
    for (std::size_t j = 0; j < ids.size(); j++)
    {
      const double t0 = claims.t0_k[ids[j]], t1 = claims.t1_k[ids[j]];
      if (t0 <= q && (q < t1 || (j + 1 == ids.size() && q == t1)))
      {
        return ids[j];
      }
    }
    if (!kp.loop)
    {
      break;
    }
  }
  return -1;
}

// The image segments (of an IMAGE of parity -1 or +1) whose box meets the box of the
// piece's normal squares |x|, |h| <= a (its segment grown by a (|n_m_i| + |n_z_i|) on axis
// i).
std::vector<std::size_t> NearImageSegments(const ImageSet *images, std::int32_t n_items,
                                           const PieceFrame &f, double a)
{
  std::vector<std::size_t> out;
  for (std::size_t i = 0; images && i < images->seg_owner.size(); i++)
  {
    const std::int32_t img = images->seg_owner[i] - n_items;
    bool meets = img >= 0 && images->parity[img] != 0;
    for (int d = 0; d < 3 && meets; d++)
    {
      const double g = a * (std::abs(f.n_m[d]) + std::abs(f.n_z[d]));
      const double b = f.A[d] + f.L * f.u[d];
      meets =
          std::min(images->seg_a[i][d], images->seg_b[i][d]) <= std::max(f.A[d], b) + g &&
          std::max(images->seg_a[i][d], images->seg_b[i][d]) >= std::min(f.A[d], b) - g;
    }
    if (meets)
    {
      out.push_back(i);
    }
  }
  return out;
}

// One SubStretches row (12.9, erratum E5): a node id only at a piece end of kind KEPT-NODE
// (an interior event is of kind 2-5); the rates rate_lo, rate_hi of each metal interval,
// then the four of each wall segment; wall the OR of its segments' flags.
void AppendSubStretch(const Stretch &st, const StretchPiece &piece, const PieceFrame &f,
                      const SubStretchReading &r, std::int64_t station0, SubStretches &b)
{
  b.chain.push_back(st.chain);
  b.claim_kind.push_back(st.kind);
  b.stretch.push_back(st.id);
  b.s_ev0.push_back(r.span.s_ev0);
  b.s_ev1.push_back(r.span.s_ev1);
  b.ev_kind0.push_back(r.span.kind0);
  b.ev_kind1.push_back(r.span.kind1);
  b.ev_node0.push_back((r.span.kind0 == kEventKeptNode) ? piece.node0 : -1);
  b.ev_node1.push_back((r.span.kind1 == kEventKeptNode) ? piece.node1 : -1);
  b.n_m.push_back(f.n_m);
  for (const MetalInterval &m : r.metal)
  {
    b.rate.push_back(m.rate_lo);
    b.rate.push_back(m.rate_hi);
  }
  std::uint8_t wall = 0;
  for (std::size_t k = 0; k < r.wall.seg.size(); k++)
  {
    b.rate.insert(b.rate.end(), r.wall.rate[k].begin(), r.wall.rate[k].end());
    wall |= r.wall.flags[k];
  }
  b.r_off.push_back(static_cast<std::int64_t>(b.rate.size()));
  b.v.push_back(r.v);
  b.n_cells.push_back(r.n_cells);
  b.wall.push_back(wall);
  b.station0.push_back(station0);
}

// The facts of a piece that its stations share.
struct PieceContext
{
  const Stretch *st = nullptr;
  const StretchPiece *piece = nullptr;
  const PieceFrame *f = nullptr;
  double h_facing = 0.0;
  std::vector<std::size_t> image_segs;
};

// The stations of one sub-stretch (12.9): the cells of CellBounds, a station at each cell's
// midpoint, its metal and wall segments moved by rate (s - s_mid) from the reading at
// s_mid; flags the walls' bits 0-1 and bit 5 when WALL-CURVED (E7) with the claim's.
void AppendStations(const PieceContext &pc, const SubStretchReading &r, std::int32_t sub,
                    const ClaimSet &claims, const StationSources &src,
                    const StationParams &p, StationLists &out)
{
  StationList &S = out.stations;
  const KeptPolyline &kp = (*src.kept)[pc.st->chain];
  const std::vector<double> bnd = CellBounds(r.span.s_ev0, r.span.s_ev1, r.n_cells);
  const double s_mid = pc.piece->s0 + 0.5 * (r.span.e0 + r.span.e1);
  std::uint8_t wall = r.wall.curved ? kStationWallCurved : 0;
  for (const std::uint8_t w : r.wall.flags)
  {
    wall |= w;
  }
  for (std::int32_t c = 0; c < r.n_cells; c++)
  {
    const double s = 0.5 * (bnd[c] + bnd[c + 1]), ds = s - s_mid;
    const std::int32_t cl =
        (pc.st->kind == kClaimKind3D) ? pc.st->id : ClaimAt(claims, pc.st->claim, s, kp);
    out.no_claim += (cl < 0);
    S.claim_kind.push_back(pc.st->kind);
    S.stretch.push_back(pc.st->id);
    S.claim.push_back(cl);
    S.chain.push_back(pc.st->chain);
    S.s.push_back(s);
    S.s_lo.push_back(bnd[c]);
    S.s_hi.push_back(bnd[c + 1]);
    S.sub_stretch.push_back(sub);
    const PieceFrame &f = *pc.f;
    const double e = s - pc.piece->s0;
    const Point3 x{f.A[0] + e * f.u[0], f.A[1] + e * f.u[1], f.A[2] + e * f.u[2]};
    S.x.push_back(x);
    S.u.push_back(f.u);
    S.n_m.push_back(f.n_m);
    S.n_z.push_back(f.n_z);
    const double kR =
        src.kR ? src.kR(pc.st->chain, s) : std::numeric_limits<double>::quiet_NaN();
    S.kR.push_back(kR);
    S.kap.push_back(kR / src.R);
    for (const MetalInterval &m : r.metal)
    {
      S.m_sheet.push_back(m.sheet);
      S.m_x_lo.push_back(m.x_lo + m.rate_lo * ds);
      S.m_x_hi.push_back(m.x_hi + m.rate_hi * ds);
      S.m_conductor.push_back(m.conductor);
      S.m_relation.push_back(m.relation);
      S.m_law.push_back(m.law);
    }
    S.m_off.push_back(static_cast<std::int64_t>(S.m_sheet.size()));
    S.h_facing.push_back(pc.h_facing);
    for (std::size_t k = 0; k < r.wall.seg.size(); k++)
    {
      std::array<double, 4> w = r.wall.seg[k];
      for (int j = 0; j < 4; j++)
      {
        w[j] += r.wall.rate[k][j] * ds;
      }
      S.w_seg.push_back(w);
      S.w_flags.push_back(r.wall.flags[k]);
      S.w_side.push_back(r.wall.side[k]);
    }
    S.w_off.push_back(static_cast<std::int64_t>(S.w_seg.size()));
    std::vector<ImageEntry> img;
    if (!pc.image_segs.empty())
    {
      StationImages(*src.images, src.n_items, pc.image_segs, x, f, p.a, img);
    }
    for (const ImageEntry &q : img)
    {
      S.i_x.push_back(q.x);
      S.i_h.push_back(q.h);
      S.i_parity.push_back(q.parity);
    }
    S.i_off.push_back(static_cast<std::int64_t>(S.i_x.size()));
    S.flags.push_back(
        static_cast<std::uint8_t>(wall | ((cl >= 0) ? (claims.flags[cl] & 7) << 2 : 0)));
  }
}

}  // namespace

void AddNarrowCells(SubStretchReading &r, const StationParams &p)
{
  const std::array<NarrowWidth, 2> nw = NarrowWidths(r.metal, p.a);
  for (std::size_t k = 0; k < 2; k++)
  {
    if (nw[k].present)
    {
      const std::int32_t n = NarrowCells(nw[k], (k == 0) ? kNarrowGapC : kNarrowStripC,
                                         r.span.s_ev1 - r.span.s_ev0, p);
      r.narrow_closing += (n == 0);
      r.n_cells = std::max(r.n_cells, n);
    }
  }
}

StationLists BuildStationLists(const SectionHomes &homes, const ClaimSet &claims,
                               const StationSources &src, const StationParams &p)
{
  std::vector<Stretch> all;
  for (std::size_t h = 0; h + 1 < homes.span_off.size(); h++)
  {
    const std::span<const std::int32_t> ids(homes.claim.data() + homes.claim_off[h],
                                            homes.claim.data() + homes.claim_off[h + 1]);
    for (std::int64_t k = homes.span_off[h]; k < homes.span_off[h + 1]; k++)
    {
      all.push_back({kClaimKindT1, static_cast<std::int32_t>(h), homes.span_chain[k],
                     homes.span_xi0[k], homes.span_xi1[k], ids});
    }
  }
  for (std::size_t c = 0; c < claims.chain.size(); c++)
  {
    if (!claims.section[c])
    {
      const KeptPolyline &kp = (*src.kept)[claims.chain[c]];
      const auto xi = StretchOfClaim(kp, claims.t0_k[c], claims.t1_k[c], p.tau_id);
      all.push_back(
          {kClaimKind3D, static_cast<std::int32_t>(c), claims.chain[c], xi[0], xi[1], {}});
    }
  }
  StationLists out;
  out.stations.m_off = out.stations.w_off = out.stations.i_off = {0};
  out.subs.r_off = {0};
  for (const Stretch &st : all)
  {
    const KeptPolyline &kp = (*src.kept)[st.chain];
    const double z0 = kp.x[0][2];
    const StationSheets sh = StationSheetsOf(src.extent, z0, src.R, src.link);
    for (const StretchPiece &piece : StretchPieces(kp, st.xi0, st.xi1, p.tau_id))
    {
      const PieceFrame f = PieceFrameOf(kp, (*src.n_metal)[st.chain], piece);
      const SheetMetal own = src.sheet_metal(f, sh.own);
      const SheetMetal facing =
          (sh.facing >= 0) ? src.sheet_metal(f, sh.facing) : SheetMetal{};
      const PieceContext pc{&st, &piece, &f, (sh.z_facing - z0) * f.n_z[2],
                            NearImageSegments(src.images, src.n_items, f, p.a)};
      const std::vector<std::int32_t> ids =
          src.walls_near ? src.walls_near(f) : std::vector<std::int32_t>{};
      const std::vector<std::array<Point3, 2>> diel =
          src.diel_near ? src.diel_near(f) : std::vector<std::array<Point3, 2>>{};
      std::vector<SubStretchReading> readings;
      try
      {
        readings = ReadPiece(piece, f, own, (sh.facing >= 0) ? &facing : nullptr, diel,
                             src.walls, ids, p);
        for (SubStretchReading &r : readings)
        {
          if (st.kind == kClaimKindT1)
          {
            AddNarrowCells(r, p);  // erratum E11b: on the sub-stretches of section claims
          }
        }
      }
      catch (const std::runtime_error &err)
      {
        // A count beyond int32 (P3B-R55 (1)): the stop names its sub-stretch's piece.
        throw std::runtime_error(fmt::format(
            "{} on chain {} (stretch {} of claim kind {}, its piece s [{:.17g}, "
            "{:.17g}])",
            err.what(), st.chain, st.id, static_cast<int>(st.kind), piece.s0, piece.s1));
      }
      for (SubStretchReading &r : readings)
      {
        const auto sub = static_cast<std::int32_t>(out.subs.chain.size());
        AppendSubStretch(st, piece, f, r, static_cast<std::int64_t>(out.stations.s.size()),
                         out.subs);
        out.no_own_interval += (r.own_conductor == kConductorNone);
        out.narrow_closing += r.narrow_closing;
        AppendStations(pc, r, sub, claims, src, p, out);
      }
    }
  }
  return out;
}

namespace
{

// One rule of the check (check_stations.py's _first): its first broken row and the count;
// with rows set, every broken row is appended there (the rows a finding names: P3B-R55
// (2)).
struct CheckRule
{
  std::vector<std::int64_t> *rows = nullptr;
  std::int64_t first = -1, count = 0;
  void Mark(bool broken, std::int64_t row)
  {
    if (broken && count++ == 0)
    {
      first = row;
    }
    if (broken && rows)
    {
      rows->push_back(row);
    }
  }
  void Report(std::vector<std::string> &out, const char *what) const
  {
    if (count > 0)
    {
      out.push_back(fmt::format("{} (first at row {}; {} rows)", what, first, count));
    }
  }
};

// The point of a kept polyline at its arclength s in [0, L] (the segment holding s; at a
// node either segment's point).
Point3 KeptPointAt(const KeptPolyline &kp, double s)
{
  const std::size_t m = kp.length.size();
  if (m == 0)
  {
    return kp.x.empty() ? Point3{} : kp.x[0];
  }
  const auto it = std::upper_bound(kp.s.begin() + 1, kp.s.begin() + m, s);
  const std::size_t j = static_cast<std::size_t>(it - kp.s.begin()) - 1;
  const Point3 &a = kp.x[j], &b = kp.x[(j + 1) % kp.x.size()];
  const double f = (kp.length[j] > 0.0) ? (s - kp.s[j]) / kp.length[j] : 0.0;
  return {a[0] + f * (b[0] - a[0]), a[1] + f * (b[1] - a[1]), a[2] + f * (b[2] - a[2])};
}

// A CSR over n rows: offsets 0 first, non-decreasing, the last one each value field's size.
bool CsrOk(const std::vector<std::int64_t> &off, std::size_t n,
           std::initializer_list<std::size_t> values)
{
  if (off.size() != n + 1 || off[0] != 0 || !std::is_sorted(off.begin(), off.end()))
  {
    return false;
  }
  const auto last = static_cast<std::size_t>(off[n]);
  return std::all_of(values.begin(), values.end(),
                     [&](std::size_t v) { return v == last; });
}

bool AllEqual(std::initializer_list<std::size_t> sizes, std::size_t n)
{
  return std::all_of(sizes.begin(), sizes.end(), [&](std::size_t v) { return v == n; });
}

// The sizes and the CSR offsets of both lists (a broken one stops the check).
bool CheckListSizes(const StationList &S, const SubStretches &B,
                    std::vector<std::string> &out)
{
  const std::size_t n = S.s.size(), nb = B.s_ev0.size(), k = out.size();
  if (!AllEqual({S.claim_kind.size(), S.stretch.size(), S.claim.size(), S.chain.size(),
                 S.s_lo.size(), S.s_hi.size(), S.sub_stretch.size(), S.x.size(), S.u.size(),
                 S.n_m.size(), S.n_z.size(), S.kap.size(), S.kR.size(), S.h_facing.size(),
                 S.flags.size()},
                n))
  {
    out.push_back("StationList sizes: a field's row count differs from s's");
  }
  if (!AllEqual({B.chain.size(), B.claim_kind.size(), B.stretch.size(), B.s_ev1.size(),
                 B.ev_kind0.size(), B.ev_kind1.size(), B.ev_node0.size(), B.ev_node1.size(),
                 B.n_m.size(), B.v.size(), B.n_cells.size(), B.wall.size(),
                 B.station0.size()},
                nb))
  {
    out.push_back("SubStretches sizes: a field's row count differs from s_ev0's");
  }
  if (!CsrOk(S.m_off, n,
             {S.m_sheet.size(), S.m_x_lo.size(), S.m_x_hi.size(), S.m_conductor.size(),
              S.m_relation.size(), S.m_law.size()}))
  {
    out.push_back("StationList.m_off: not a CSR over m_sheet, m_x_lo, m_x_hi, m_conductor, "
                  "m_relation, m_law");
  }
  if (!CsrOk(S.w_off, n, {S.w_seg.size(), S.w_flags.size(), S.w_side.size()}))
  {
    out.push_back("StationList.w_off: not a CSR over w_seg, w_flags, w_side");
  }
  if (!CsrOk(S.i_off, n, {S.i_x.size(), S.i_h.size(), S.i_parity.size()}))
  {
    out.push_back("StationList.i_off: not a CSR over i_x, i_h, i_parity");
  }
  if (!CsrOk(B.r_off, nb, {B.rate.size()}))
  {
    out.push_back("SubStretches.r_off: not a CSR over rate");
  }
  return out.size() == k;
}

// A loop's canonical start between sub-stretches b0 and b1 = b0 + 1 (the first ending at L,
// the next starting at s1 = 0): both events kept node 0 (erratum E5); no number is shared.
bool LoopStartBetween(const SubStretches &B, std::int64_t b0, std::int64_t b1, double s1)
{
  return b1 == b0 + 1 && s1 == 0.0 && B.ev_kind1[b0] == kEventKeptNode &&
         B.ev_node1[b0] == 0 && B.ev_kind0[b1] == kEventKeptNode && B.ev_node0[b1] == 0;
}

// Rows i and i + 1 of one stretch (the same claim kind and stretch id).
template <typename L>
bool SameStretch(const L &l, std::int64_t i)
{
  return l.claim_kind[i + 1] == l.claim_kind[i] && l.stretch[i + 1] == l.stretch[i];
}

// check_stations.py's rules_cells: the weights, s in its cell, the partition of a stretch
// (ONE number at a shared end), the sort, the sub-stretch holding the cell on its chain and
// stretch, the rule v (s_hi - s_lo) / 2 <= t / 8 (the stored ends' rounding allowed).
void CheckCells(const StationList &S, const SubStretches &B, const StationParams &p,
                std::vector<std::string> &out, std::vector<std::int64_t> &named)
{
  const std::int64_t n = std::ssize(S.s), nb = std::ssize(B.s_ev0);
  const double t = StationTolerance(p), eps = 4.0 * std::numeric_limits<double>::epsilon();
  CheckRule weight{&named}, inside{&named}, partition{&named}, sorted{&named},
      index{&named}, holds{&named}, line{&named}, rule{&named};
  for (std::int64_t i = 0; i < n; i++)
  {
    weight.Mark(!(S.s_hi[i] - S.s_lo[i] > 0.0), i);
    inside.Mark(S.s[i] < S.s_lo[i] || S.s[i] > S.s_hi[i], i);
    const std::int64_t j = S.sub_stretch[i], j1 = (i + 1 < n) ? S.sub_stretch[i + 1] : -1;
    const bool start =
        j >= 0 && j1 > 0 && j1 < nb && LoopStartBetween(B, j, j1, S.s_lo[i + 1]);
    partition.Mark(i + 1 < n && SameStretch(S, i) && S.s_lo[i + 1] != S.s_hi[i] && !start,
                   i + 1);
    sorted.Mark(i + 1 < n && std::pair(S.claim_kind[i + 1], S.stretch[i + 1]) <
                                 std::pair(S.claim_kind[i], S.stretch[i]),
                i + 1);
    index.Mark(j < 0 || j >= nb, i);
    if (j < 0 || j >= nb)
    {
      continue;
    }
    holds.Mark(B.s_ev0[j] > S.s_lo[i] || S.s_hi[i] > B.s_ev1[j], i);
    line.Mark(B.chain[j] != S.chain[i] || B.stretch[j] != S.stretch[i] ||
                  B.claim_kind[j] != S.claim_kind[i],
              i);
    const double w = S.s_hi[i] - S.s_lo[i] - eps * std::max(1.0, std::abs(S.s[i]));
    rule.Mark(B.v[j] * w / 2.0 > t / 8.0 * (1.0 + kCheckSlack), i);
  }
  weight.Report(out, "StationList.s_hi - s_lo: a weight not positive");
  inside.Report(out, "StationList.s: outside its cell [s_lo, s_hi]");
  partition.Report(out,
                   "StationList.s_lo: a cell of a stretch does not start where the one "
                   "before ends (bit for bit)");
  sorted.Report(out, "StationList: rows not sorted by (claim_kind, stretch)");
  index.Report(out, "StationList.sub_stretch: not an id of LIST SubStretches");
  holds.Report(out, "StationList.sub_stretch: its sub-stretch does not hold the cell");
  line.Report(out,
              "StationList.sub_stretch: its sub-stretch lies on another chain or stretch");
  rule.Report(out, "StationList: the rule v (s_hi - s_lo) / 2 <= t/8 fails");
}

// The sub-stretches list their stations: n_cells summing to the station count, station0 ..
// station0 + n_cells - 1 each, every station's sub_stretch the sub-stretch listing it.
// False at a sum that differs (a finding that names no row).
bool CheckStation0(const StationList &S, const SubStretches &B,
                   std::vector<std::string> &out, std::vector<std::int64_t> &named)
{
  std::int64_t total = 0;
  for (const std::int32_t c : B.n_cells)
  {
    total += (c < 0) ? std::ssize(S.s) + 1 : c;  // a negative count breaks the sum
  }
  if (total != std::ssize(S.s))
  {
    out.push_back("SubStretches.n_cells: their sum differs from the station count");
    return false;
  }
  CheckRule first{&named}, listed{&named};
  std::int64_t i = 0;
  for (std::int64_t b = 0; b < std::ssize(B.n_cells); b++)
  {
    for (std::int32_t k = 0; k < B.n_cells[b]; k++, i++)
    {
      first.Mark(B.station0[b] + k != i, i);
      listed.Mark(S.sub_stretch[i] != b, i);
    }
  }
  first.Report(out, "SubStretches.station0 / n_cells: its stations are not station0 .. "
                    "station0 + n_cells - 1");
  listed.Report(out,
                "SubStretches.station0: a station's sub_stretch is not the sub-stretch "
                "listing it");
  return true;
}

bool Finite3(const Point3 &v)
{
  return std::isfinite(v[0]) && std::isfinite(v[1]) && std::isfinite(v[2]);
}

double MaxAbsDiff(const Point3 &a, const Point3 &b)
{
  return std::max({std::abs(a[0] - b[0]), std::abs(a[1] - b[1]), std::abs(a[2] - b[2])});
}

// The NaN kap of a station (no SECTION reading at it: erratum E12), counted by claim kind
// with its cell's length.
void CountNanKap(const StationList &S, std::int64_t i, StationCheck &c)
{
  if (std::isnan(S.kap[i]) && S.claim_kind[i] <= kClaimKind3D)
  {
    c.kap_nan[S.claim_kind[i]]++;
    c.kap_nan_length[S.claim_kind[i]] += S.s_hi[i] - S.s_lo[i];
  }
}

// check_stations.py's rules_frame and the kept polyline: every value finite (h_facing NaN =
// no facing sheet; kap and kR NaN together, erratum E12), u and n_m unit and orthogonal
// within tau_id, n_z = u x n_m, n_m the sub-stretch's, x the chain's kept point at s.
void CheckFrame(const StationList &S, const SubStretches &B,
                const std::vector<KeptPolyline> &kept, double tau, StationCheck &c,
                std::vector<std::int64_t> &named)
{
  CheckRule kind{&named}, finite{&named}, pair{&named}, unit{&named}, cross{&named},
      normal{&named}, chain{&named}, point{&named};
  for (std::int64_t i = 0; i < std::ssize(S.s); i++)
  {
    kind.Mark(S.claim_kind[i] > kClaimKind3D, i);
    finite.Mark(!std::isfinite(S.s[i]) || !std::isfinite(S.s_lo[i]) ||
                    !std::isfinite(S.s_hi[i]) || !Finite3(S.x[i]) || !Finite3(S.u[i]) ||
                    !Finite3(S.n_m[i]) || !Finite3(S.n_z[i]) || std::isinf(S.kap[i]) ||
                    std::isinf(S.kR[i]) || std::isinf(S.h_facing[i]),
                i);
    pair.Mark(std::isnan(S.kap[i]) != std::isnan(S.kR[i]), i);
    CountNanKap(S, i, c);
    const Point3 &u = S.u[i], &nm = S.n_m[i];
    unit.Mark(std::abs(std::sqrt(Dot(u, u)) - 1.0) > tau ||
                  std::abs(std::sqrt(Dot(nm, nm)) - 1.0) > tau ||
                  std::abs(Dot(u, nm)) > tau,
              i);
    cross.Mark(MaxAbsDiff(Cross(u, nm), S.n_z[i]) > tau, i);
    const std::int64_t j = S.sub_stretch[i];
    normal.Mark(j >= 0 && j < std::ssize(B.n_m) && MaxAbsDiff(B.n_m[j], nm) > tau, i);
    const bool on = S.chain[i] >= 0 && S.chain[i] < std::ssize(kept);
    chain.Mark(!on, i);
    point.Mark(on && !(MaxAbsDiff(KeptPointAt(kept[S.chain[i]], S.s[i]), S.x[i]) <=
                       tau * std::max(1.0, std::abs(S.s[i]))),
               i);
  }
  std::vector<std::string> &out = c.findings;
  kind.Report(out, "StationList.claim_kind: not 0 (T1) or 1 (3D)");
  finite.Report(out,
                "StationList.s / s_lo / s_hi / x / u / n_m / n_z / kap / kR / h_facing: "
                "a value not finite (kap, kR or h_facing NaN exempt)");
  pair.Report(out, "StationList.kap / kR: one NaN without the other");
  unit.Report(out, "StationList.u / n_m: not unit or not orthogonal within tau_id");
  cross.Report(out, "StationList.n_z: not u x n_m");
  normal.Report(out, "StationList.n_m: not its sub-stretch's n_m");
  chain.Report(out, "StationList.chain: not a chain of the kept polylines");
  point.Report(out, "StationList.x: not the chain's kept point at s within tau_id");
}

// check_stations.py's rules_content and the image entries, one mark a station: its metal
// intervals (finite ordered ends in abs(x) <= a; conductor ids in [0, n_conductors); the
// sheet, relation and law words; an own-sheet interval [0, x > 0] of relation SAME: n_m
// into the metal), its wall segments (in the box; w_side +1 / -1 / 0; flags bits 0-1 its
// segments' w_flags) and its image entries (parity -1 / +1; x, h in the box).
void CheckContent(const StationList &S, const StationParams &p, std::int32_t n_conductors,
                  std::vector<std::string> &out, std::vector<std::int64_t> &named)
{
  const double box = p.a * (1.0 + p.tau_id);
  const auto in_box = [box](double x) { return std::abs(x) <= box; };  // false on NaN
  CheckRule ends{&named}, conductor{&named}, words{&named}, own{&named}, seg{&named},
      side{&named}, wall{&named}, parity{&named}, image{&named};
  for (std::int64_t i = 0; i < std::ssize(S.s); i++)
  {
    bool bad_ends = false, bad_id = false, bad_word = false, has_own = false;
    for (std::int64_t k = S.m_off[i]; k < S.m_off[i + 1]; k++)
    {
      const double lo = S.m_x_lo[k], hi = S.m_x_hi[k];
      bad_ends = bad_ends || !(lo < hi && in_box(lo) && in_box(hi));
      bad_id = bad_id || S.m_conductor[k] < 0 || S.m_conductor[k] >= n_conductors;
      bad_word = bad_word || S.m_relation[k] < kRelationSame ||
                 S.m_relation[k] > kRelationOther || S.m_law[k] > kLawLsSheet ||
                 S.m_sheet[k] > 1;
      has_own = has_own || (S.m_sheet[k] == 0 && lo == 0.0 && hi > 0.0 &&
                            S.m_relation[k] == kRelationSame);
    }
    ends.Mark(bad_ends, i);
    conductor.Mark(bad_id, i);
    words.Mark(bad_word, i);
    own.Mark(!has_own, i);
    bool bad_seg = false, bad_side = false, bad_parity = false, bad_image = false;
    std::uint8_t bits = 0;
    for (std::int64_t k = S.w_off[i]; k < S.w_off[i + 1]; k++)
    {
      bad_seg = bad_seg || !std::all_of(S.w_seg[k].begin(), S.w_seg[k].end(), in_box);
      bad_side = bad_side || S.w_side[k] < -1 || S.w_side[k] > 1;
      bits |= S.w_flags[k] & (kStationWallInside | kStationWallOutline);
    }
    for (std::int64_t k = S.i_off[i]; k < S.i_off[i + 1]; k++)
    {
      bad_parity = bad_parity || (S.i_parity[k] != -1 && S.i_parity[k] != 1);
      bad_image = bad_image || !(in_box(S.i_x[k]) && in_box(S.i_h[k]));
    }
    seg.Mark(bad_seg, i);
    side.Mark(bad_side, i);
    wall.Mark((S.flags[i] & (kStationWallInside | kStationWallOutline)) != bits, i);
    parity.Mark(bad_parity, i);
    image.Mark(bad_image, i);
  }
  ends.Report(out, "StationList.m_x_lo / m_x_hi: an interval empty or outside abs(x) <= a");
  conductor.Report(out, "StationList.m_conductor: outside [0, n_conductors)");
  words.Report(out, "StationList.m_relation / m_law / m_sheet: a word outside the list's");
  own.Report(out, "StationList.m_*: no own-sheet interval [0, x > 0] of relation SAME (n_m "
                  "not into the metal)");
  seg.Report(out, "StationList.w_seg: a segment end outside the box");
  side.Report(out, "StationList.w_side: not +1 / -1 / 0");
  wall.Report(out, "StationList.flags bits 0-1: the wall bits differ from its segments' "
                   "(w_flags)");
  parity.Report(out, "StationList.i_parity: not -1 / +1");
  image.Report(out, "StationList.i_x / i_h: an image entry outside the box");
}

// check_stations.py's rules_rates: a sub-stretch's rate count = its stations' content (2 a
// metal interval, 4 a wall segment), one content a sub-stretch, every interval end of a
// station = the one of the station before it in its sub-stretch moved by its rate x the
// distance, within tau_id max(1, |end|); bit 5 (WALL_CURVED, E7) one value a sub-stretch,
// and a curved one's wall rates all 0 (not a rule of the recorder's check: named).
void CheckRates(const StationList &S, const SubStretches &B, double tau,
                std::vector<std::string> &out, std::vector<std::int64_t> &named)
{
  CheckRule count{&named}, same{&named}, moved{&named}, curved{&named};
  for (std::int64_t i = 0; i < std::ssize(S.s); i++)
  {
    const std::int64_t j = S.sub_stretch[i];
    if (j < 0 || j >= std::ssize(B.s_ev0))
    {
      continue;
    }
    const std::int64_t nm = S.m_off[i + 1] - S.m_off[i], nw = S.w_off[i + 1] - S.w_off[i];
    const bool counted = B.r_off[j + 1] - B.r_off[j] == 2 * nm + 4 * nw;
    const bool prev = i > 0 && S.sub_stretch[i - 1] == j;
    const bool differ =
        prev && (S.m_off[i] - S.m_off[i - 1] != nm || S.w_off[i] - S.w_off[i - 1] != nw);
    count.Mark(!counted, i);
    same.Mark(differ, i);
    const double *rate = B.rate.data() + B.r_off[j];
    const bool bit5 = (S.flags[i] & kStationWallCurved) != 0;
    bool bad5 = prev && bit5 != ((S.flags[i - 1] & kStationWallCurved) != 0);
    for (std::int64_t k = 0; bit5 && counted && k < 4 * nw; k++)
    {
      bad5 = bad5 || rate[2 * nm + k] != 0.0;
    }
    curved.Mark(bad5, i);
    if (!prev || differ || !counted)
    {
      continue;
    }
    const double ds = S.s[i] - S.s[i - 1];
    bool bad = false;
    const auto end = [&](double x1, double x0, double r)
    { bad = bad || !(std::abs(x1 - x0 - r * ds) <= tau * std::max(1.0, std::abs(x1))); };
    const std::int64_t m1 = S.m_off[i], m0 = S.m_off[i - 1];
    for (std::int64_t k = 0; k < nm; k++)
    {
      end(S.m_x_lo[m1 + k], S.m_x_lo[m0 + k], rate[2 * k]);
      end(S.m_x_hi[m1 + k], S.m_x_hi[m0 + k], rate[2 * k + 1]);
    }
    const std::int64_t w1 = S.w_off[i], w0 = S.w_off[i - 1];
    for (std::int64_t k = 0; k < 4 * nw; k++)
    {
      end(S.w_seg[w1 + k / 4][k % 4], S.w_seg[w0 + k / 4][k % 4], rate[2 * nm + k]);
    }
    moved.Mark(bad, i);
  }
  count.Report(out,
               "SubStretches.r_off: its rate count differs from its stations' content");
  same.Report(out, "StationList: two stations of one sub-stretch hold different contents");
  moved.Report(out,
               "StationList.m_x_lo / m_x_hi / w_seg: an end not moved by its rate x the "
               "distance (SubStretches.rate)");
  curved.Report(out, "StationList.flags bit 5 (WALL_CURVED): two values in one sub-stretch "
                     "or a curved sub-stretch's wall rates not all 0");
}

// Erratum E11's cells of a SECTION sub-stretch b (E11b) read at its first station
// (check_stations.py's narrow_expected): each narrow width there moved to the midpoint by
// its x_hi rate, the cells it asks (1 where none) and the largest half-cell move in eighths
// of tol(d_min).
std::pair<std::int32_t, double> NarrowAt(const StationList &S, const SubStretches &B,
                                         std::int64_t b, const StationParams &p)
{
  const std::int64_t k = B.station0[b];
  std::pair<std::int32_t, double> out{1, 0.0};
  if (k < 0 || k >= std::ssize(S.s))
  {
    return out;
  }
  std::vector<MetalInterval> metal;
  for (std::int64_t i = S.m_off[k]; i < S.m_off[k + 1]; i++)
  {
    const std::int64_t q = B.r_off[b] + 2 * (i - S.m_off[k]) + 1;
    metal.push_back({S.m_sheet[i], 0, 0, 0, S.m_x_lo[i], S.m_x_hi[i], 0.0,
                     (q < B.r_off[b + 1]) ? B.rate[q] : 0.0});
  }
  const double l = B.s_ev1[b] - B.s_ev0[b], ds = 0.5 * (B.s_ev0[b] + B.s_ev1[b]) - S.s[k];
  const std::array<NarrowWidth, 2> nw = NarrowWidths(metal, p.a);
  for (std::size_t j = 0; j < 2; j++)
  {
    const double c = (j == 0) ? kNarrowGapC : kNarrowStripC;
    const NarrowWidth w{nw[j].present, nw[j].d + nw[j].rate * ds, nw[j].rate};
    const std::int32_t n = w.present ? NarrowCells(w, c, l, p) : 0;
    if (n > 0)
    {
      const double tol = NarrowTolerance(p, c, w.d - 0.5 * std::abs(w.rate) * l);
      out = {
          std::max(out.first, n),
          std::max(out.second, std::abs(w.rate) * l / (2.0 * B.n_cells[b]) / (tol / 8.0))};
    }
  }
  return out;
}

// check_stations.py's rules_sub: every value finite, s_ev0 < s_ev1, a stretch's events
// shared bit for bit (a loop's canonical start exempt) and of one kind and node, its ends
// STRETCH-END, the kinds and kept-node ids (erratum E5), v the largest rate magnitude,
// n_cells max(1, ceil(4 v l / t), each narrow width's cells: E11) with the narrow widths'
// eighth, and wall its stations' wall bits.
void CheckSubs(const StationList &S, const SubStretches &B, const StationParams &p,
               std::vector<std::string> &out, std::vector<std::int64_t> &named)
{
  const std::int64_t nb = std::ssize(B.s_ev0);
  const double t = StationTolerance(p);
  std::vector<std::uint8_t> wall(static_cast<std::size_t>(nb), 0);
  for (std::int64_t i = 0; i < std::ssize(S.s); i++)
  {
    if (S.sub_stretch[i] >= 0 && S.sub_stretch[i] < nb)
    {
      wall[S.sub_stretch[i]] |= S.flags[i] & (kStationWallInside | kStationWallOutline);
    }
  }
  CheckRule finite{&named}, order{&named}, shared{&named}, first{&named}, last{&named},
      node{&named}, kinds{&named}, largest{&named}, cells{&named}, eighth{&named},
      walls{&named};
  for (std::int64_t b = 0; b < nb; b++)
  {
    const bool next = b + 1 < nb && SameStretch(B, b),
               prev = b > 0 && SameStretch(B, b - 1);
    double mx = 0.0;
    bool fin = std::isfinite(B.s_ev0[b]) && std::isfinite(B.s_ev1[b]) &&
               Finite3(B.n_m[b]) && std::isfinite(B.v[b]);
    for (std::int64_t k = B.r_off[b]; k < B.r_off[b + 1]; k++)
    {
      fin = fin && std::isfinite(B.rate[k]);
      mx = std::max(mx, std::abs(B.rate[k]));
    }
    finite.Mark(!fin, b);
    order.Mark(!(B.s_ev0[b] < B.s_ev1[b]), b);
    shared.Mark(next && B.s_ev0[b + 1] != B.s_ev1[b] &&
                    !LoopStartBetween(B, b, b + 1, B.s_ev0[b + 1]),
                b + 1);
    first.Mark(!prev && B.ev_kind0[b] != kEventStretchEnd, b);
    last.Mark(!next && B.ev_kind1[b] != kEventStretchEnd, b);
    node.Mark(B.ev_kind0[b] > kEventDielBox || B.ev_kind1[b] > kEventDielBox ||
                  (B.ev_kind0[b] == kEventKeptNode) != (B.ev_node0[b] >= 0) ||
                  (B.ev_kind1[b] == kEventKeptNode) != (B.ev_node1[b] >= 0),
              b);
    kinds.Mark(
        next && (B.ev_kind0[b + 1] != B.ev_kind1[b] || B.ev_node0[b + 1] != B.ev_node1[b]),
        b + 1);
    largest.Mark(!(std::abs(B.v[b] - mx) <= p.tau_id * std::max(1.0, mx)), b);
    const double n = 4.0 * B.v[b] * (B.s_ev1[b] - B.s_ev0[b]) / t - 1e-12;
    const std::pair<std::int32_t, double> narrow =
        (B.claim_kind[b] == kClaimKindT1)
            ? NarrowAt(S, B, b, p)
            : std::pair<std::int32_t, double>{1, 0.0};  // E11b
    cells.Mark(
        !(std::max({1.0, std::ceil(n), static_cast<double>(narrow.first)}) == B.n_cells[b]),
        b);
    eighth.Mark(narrow.second > 1.0 + kCheckSlack, b);
    walls.Mark(wall[b] != B.wall[b], b);
  }
  finite.Report(out, "SubStretches.s_ev0 / s_ev1 / n_m / rate / v: a value not finite");
  order.Report(out, "SubStretches.s_ev0 / s_ev1: not s_ev0 < s_ev1");
  shared.Report(out, "SubStretches.s_ev0: an event not shared bit for bit with the "
                     "sub-stretch before");
  first.Report(out, "SubStretches.ev_kind0: a stretch's first event not STRETCH-END");
  last.Report(out, "SubStretches.ev_kind1: a stretch's last event not STRETCH-END");
  node.Report(out, "SubStretches.ev_node0 / ev_node1: -1 unless its ev_kind is KEPT-NODE, "
                   "an index there (a kind beyond DIEL-BOX)");
  kinds.Report(out, "SubStretches.ev_kind / ev_node: a shared event of two kinds or nodes");
  largest.Report(out, "SubStretches.v: not the largest rate magnitude");
  cells.Report(out, "SubStretches.n_cells: not max(1, ceil(4 v l / t), each narrow width's "
                    "cells (E11))");
  eighth.Report(out, "StationList.m_x_hi: a narrow width moves above an eighth of its "
                     "tolerance in half a cell (E11)");
  walls.Report(out, "SubStretches.wall: not its stations' wall bits");
}

// check_stations.py's rules_claims and what the claim set shows: every station's claim an
// id of ClaimSet on the station's chain holding s (t0_k <= s <= t1_k within tau_id; on a
// loop s
// - L or s + L), flags bits 2-4 its ClaimSet.flags exactly (TRUNC_COND exactly on the
// stations of TRUNC-COND claims), a 3D stretch's stations its own claim, not a section.
void CheckClaims(const StationList &S, const ClaimSet &claims,
                 const std::vector<KeptPolyline> &kept, double tau,
                 std::vector<std::string> &out, std::vector<std::int64_t> &named)
{
  const std::int64_t nc = AllEqual({claims.t0_k.size(), claims.t1_k.size(),
                                    claims.section.size(), claims.flags.size()},
                                   claims.chain.size())
                              ? std::ssize(claims.chain)
                              : 0;
  CheckRule none{&named}, id{&named}, holds{&named}, bits{&named}, own{&named};
  for (std::int64_t i = 0; i < std::ssize(S.s); i++)
  {
    const std::int64_t c = S.claim[i];
    none.Mark(c < 0, i);
    id.Mark(c >= nc, i);
    if (c < 0 || c >= nc)
    {
      continue;
    }
    bool in = false;
    if (claims.chain[c] == S.chain[i] && S.chain[i] >= 0 && S.chain[i] < std::ssize(kept))
    {
      const KeptPolyline &kp = kept[S.chain[i]];
      const double L = kp.loop ? kp.s.back() : 0.0;
      for (const double s : {S.s[i], S.s[i] - L, S.s[i] + L})
      {
        in = in || (claims.t0_k[c] - tau <= s && s <= claims.t1_k[c] + tau);
      }
    }
    holds.Mark(!in, i);
    const int mine = S.flags[i] & (kStationSTaper | kStationTaperNb | kStationTruncCond);
    bits.Mark(
        mine != ((claims.flags[c] & (kClaimSTaper | kClaimTaperNb | kClaimTruncCond)) << 2),
        i);  // bits 3-4 (STATION-CHECK, OPEN-FACE) are the claim's alone
    own.Mark(S.claim_kind[i] == kClaimKind3D &&
                 (c != S.stretch[i] || claims.section[c] != 0),
             i);
  }
  none.Report(out, "StationList.claim: no claim holds the station's point");
  id.Report(out, "StationList.claim: not an id of LIST ClaimSet");
  holds.Report(out, "StationList.claim: its claim is on another chain or does not hold s");
  bits.Report(out, "StationList.flags bits 2-4: not its claim's ClaimSet.flags (S_TAPER, "
                   "TAPER_NB, TRUNC_COND)");
  own.Report(out, "StationList.claim: a 3D stretch's station not of its own non-section "
                  "claim");
}

}  // namespace

StationCheck CheckStationLists(const StationLists &lists, const ClaimSet &claims,
                               const std::vector<KeptPolyline> &kept,
                               const StationParams &p, std::int32_t n_conductors)
{
  const StationList &S = lists.stations;
  const SubStretches &B = lists.subs;
  StationCheck c;
  std::vector<std::string> &out = c.findings;
  std::vector<std::int64_t> rows,
      sub_rows;  // the broken rows: of StationList, SubStretches
  if (!CheckListSizes(S, B, out))
  {
    c.rowless_finding = true;
    return c;
  }
  CheckCells(S, B, p, out, rows);
  c.rowless_finding = !CheckStation0(S, B, out, rows);
  CheckFrame(S, B, kept, p.tau_id, c, rows);
  CheckContent(S, p, n_conductors, out, rows);
  CheckRates(S, B, p.tau_id, out, rows);
  CheckSubs(S, B, p, out, sub_rows);
  CheckClaims(S, claims, kept, p.tau_id, out, rows);
  // The claims the findings name: a station row's claim, a sub-stretch row's stations'. A
  // named row that holds no claim (its claim below 0 or not an id; a sub-stretch row with
  // no station in range) is a row-less finding: every claim is flagged.
  const std::int64_t n_claims = std::ssize(claims.chain);
  for (const std::int64_t b : sub_rows)
  {
    if (b < 0 || b >= std::ssize(B.station0) || b >= std::ssize(B.n_cells))
    {
      c.rowless_finding = true;
      continue;
    }
    const std::int64_t i0 = B.station0[b], i1 = i0 + B.n_cells[b];
    bool any = false;
    for (std::int64_t i = std::max<std::int64_t>(i0, 0); i < i1 && i < std::ssize(S.s); i++)
    {
      rows.push_back(i);
      any = true;
    }
    c.rowless_finding = c.rowless_finding || !any;
  }
  for (const std::int64_t i : rows)
  {
    if (i >= 0 && i < std::ssize(S.claim) && S.claim[i] >= 0 && S.claim[i] < n_claims)
    {
      c.claims.push_back(S.claim[i]);
    }
    else
    {
      c.rowless_finding = true;
    }
  }
  std::sort(c.claims.begin(), c.claims.end());
  c.claims.erase(std::unique(c.claims.begin(), c.claims.end()), c.claims.end());
  return c;
}

namespace
{

// NumPy's dtype string of an element type (the recorder's dtype.str).
const char *NpyDescr(std::uint8_t)
{
  return "|u1";
}
const char *NpyDescr(std::int8_t)
{
  return "|i1";
}
const char *NpyDescr(std::uint16_t)
{
  return "<u2";
}
const char *NpyDescr(std::int32_t)
{
  return "<i4";
}
const char *NpyDescr(std::int64_t)
{
  return "<i8";
}
const char *NpyDescr(double)
{
  return "<f8";
}

// A field as its C-order little-endian array: shape (n), or (n, N) for N-arrays. A length
// field is written times k (the classification's units to mesh units, W-78-9; 1 / k for
// a curvature); k = 1 writes the bytes as they are.
template <typename T>
npy::NpyArray FieldArray(const std::vector<T> &v, double k = 1.0)
{
  static_assert(std::endian::native == std::endian::little);
  npy::NpyArray a;
  if constexpr (std::is_arithmetic_v<T>)
  {
    a.descr = NpyDescr(T{});
    a.shape = {v.size()};
  }
  else
  {
    using E = typename T::value_type;
    static_assert(std::is_arithmetic_v<E> && sizeof(T) == sizeof(E) * std::tuple_size_v<T>);
    a.descr = NpyDescr(E{});
    a.shape = {v.size(), std::tuple_size_v<T>};
  }
  if (k == 1.0)
  {
    a.data.assign(reinterpret_cast<const char *>(v.data()), v.size() * sizeof(T));
    return a;
  }
  std::vector<T> scaled(v);
  for (T &e : scaled)
  {
    if constexpr (std::is_arithmetic_v<T>)
    {
      e *= k;
    }
    else
    {
      for (auto &c : e)
      {
        c *= k;
      }
    }
  }
  a.data.assign(reinterpret_cast<const char *>(scaled.data()), scaled.size() * sizeof(T));
  return a;
}

// Every field of the two lists in the recorder's order (12.9; errata E2, E5): f(list, name,
// array), the lengths times k (mesh units, W-78-9).
template <typename F>
void VisitStationFields(const StationLists &lists, double k, F &&f)
{
  const StationList &S = lists.stations;
  const char *l = "StationList";
  f(l, "claim_kind", FieldArray(S.claim_kind));
  f(l, "stretch", FieldArray(S.stretch));
  f(l, "claim", FieldArray(S.claim));
  f(l, "chain", FieldArray(S.chain));
  f(l, "s", FieldArray(S.s, k));
  f(l, "s_lo", FieldArray(S.s_lo, k));
  f(l, "s_hi", FieldArray(S.s_hi, k));
  f(l, "sub_stretch", FieldArray(S.sub_stretch));
  f(l, "x", FieldArray(S.x, k));
  f(l, "u", FieldArray(S.u));
  f(l, "n_m", FieldArray(S.n_m));
  f(l, "n_z", FieldArray(S.n_z));
  f(l, "kap", FieldArray(S.kap, 1.0 / k));
  f(l, "kR", FieldArray(S.kR));
  f(l, "m_off", FieldArray(S.m_off));
  f(l, "m_sheet", FieldArray(S.m_sheet));
  f(l, "m_x_lo", FieldArray(S.m_x_lo, k));
  f(l, "m_x_hi", FieldArray(S.m_x_hi, k));
  f(l, "m_conductor", FieldArray(S.m_conductor));
  f(l, "m_relation", FieldArray(S.m_relation));
  f(l, "m_law", FieldArray(S.m_law));
  f(l, "h_facing", FieldArray(S.h_facing, k));
  f(l, "w_off", FieldArray(S.w_off));
  f(l, "w_seg", FieldArray(S.w_seg, k));
  f(l, "w_flags", FieldArray(S.w_flags));
  f(l, "w_side", FieldArray(S.w_side));
  f(l, "i_off", FieldArray(S.i_off));
  f(l, "i_x", FieldArray(S.i_x, k));
  f(l, "i_h", FieldArray(S.i_h, k));
  f(l, "i_parity", FieldArray(S.i_parity));
  f(l, "flags", FieldArray(S.flags));
  const SubStretches &B = lists.subs;
  l = "SubStretches";
  f(l, "chain", FieldArray(B.chain));
  f(l, "claim_kind", FieldArray(B.claim_kind));
  f(l, "stretch", FieldArray(B.stretch));
  f(l, "s_ev0", FieldArray(B.s_ev0, k));
  f(l, "s_ev1", FieldArray(B.s_ev1, k));
  f(l, "ev_kind0", FieldArray(B.ev_kind0));
  f(l, "ev_kind1", FieldArray(B.ev_kind1));
  f(l, "ev_node0", FieldArray(B.ev_node0));
  f(l, "ev_node1", FieldArray(B.ev_node1));
  f(l, "n_m", FieldArray(B.n_m));
  f(l, "r_off", FieldArray(B.r_off));
  f(l, "rate", FieldArray(B.rate));
  f(l, "v", FieldArray(B.v));
  f(l, "n_cells", FieldArray(B.n_cells));
  f(l, "wall", FieldArray(B.wall));
  f(l, "station0", FieldArray(B.station0));
}

}  // namespace

std::map<std::string, std::string> StationFiles(const StationLists &lists,
                                                const StationFileFacts &facts)
{
  using json = nlohmann::json;
  std::map<std::string, std::string> files;
  json arrays = json::array();
  VisitStationFields(lists, facts.length_scale,
                     [&](const char *list, const char *name, const npy::NpyArray &a)
                     {
                       const std::string file = std::string(list) + "." + name + ".npy";
                       files[file] = npy::FormatNpy(a);
                       arrays.push_back({{"list", list},
                                         {"name", name},
                                         {"file", file},
                                         {"dtype", a.descr},
                                         {"shape", a.shape},
                                         {"sha256", StationSha256Hex(a.data)}});
                     });
  const json header = {
      {"schema", "p3b-stations-1"},
      {"R", facts.R},
      {"t_R", facts.t_R},
      {"a_R", facts.a_R},
      {"delta", facts.t_R * facts.R / 8.0},
      {"delta_R", facts.t_R / 8.0},
      // The recorder's words for a mesh in micrometres (the builder's reader compares them,
      // note 11.9); another unit is named in them, and unit_m is one mesh unit in metres.
      {"units",
       (std::abs(facts.unit_m - 1.0e-6) <= 1.0e-18)
           ? std::string("mesh units (um); kap 1 / mesh unit")
           : fmt::format("mesh units ({:.9g} m); kap 1 / mesh unit", facts.unit_m)},
      {"unit_m", facts.unit_m},
      {"mesh_sha256", facts.mesh_sha256},
      {"identification_digest", facts.identification_digest},
      {"n_stations", lists.stations.s.size()},
      {"n_sub", lists.subs.s_ev0.size()},
      {"n_conductors", facts.n_conductors},
      {"check_findings", facts.check_findings},
      {"arrays", arrays},
      {"sha256_of", "the array's C-order little-endian bytes (numpy tobytes)"}};
  files["header.json"] = header.dump(1) + "\n";
  return files;
}

std::map<std::string, std::string> DeviceListFiles(const ClaimSet &claims,
                                                   const SectionHomes &homes,
                                                   const DeviceConductors &conductors,
                                                   const KeptDevice &device, double k)
{
  std::map<std::string, std::string> files;
  const auto f = [&](const char *list, const char *name, const npy::NpyArray &a)
  { files[std::string(list) + "." + name + ".npy"] = npy::FormatNpy(a); };
  const char *l = "ClaimSet";
  f(l, "chain", FieldArray(claims.chain));
  f(l, "t0_k", FieldArray(claims.t0_k, k));
  f(l, "t1_k", FieldArray(claims.t1_k, k));
  f(l, "t0_r", FieldArray(claims.t0_r, k));
  f(l, "t1_r", FieldArray(claims.t1_r, k));
  f(l, "section", FieldArray(claims.section));
  f(l, "reasons", FieldArray(claims.reasons));
  f(l, "first", FieldArray(claims.first));
  f(l, "flags", FieldArray(claims.flags));
  l = "SectionHomes";
  f(l, "span_off", FieldArray(homes.span_off));
  f(l, "span_chain", FieldArray(homes.span_chain));
  f(l, "span_xi0", FieldArray(homes.span_xi0, k));
  f(l, "span_xi1", FieldArray(homes.span_xi1, k));
  f(l, "claim_off", FieldArray(homes.claim_off));
  f(l, "claim", FieldArray(homes.claim));
  f(l, "flags", FieldArray(homes.flags));
  f(l, "entry_off", FieldArray(homes.entry_off));
  f(l, "entry", FieldArray(homes.entry));
  f(l, "band_off", FieldArray(homes.band_off));
  f(l, "band", FieldArray(homes.band));
  f(l, "varying", FieldArray(homes.varying));
  f(l, "facing_off", FieldArray(homes.facing_off));
  f(l, "facing", FieldArray(homes.facing));
  l = "DeviceConductors";
  f(l, "conductor_of_triangle", FieldArray(conductors.conductor_of_triangle));
  f(l, "conductor_of_subedge", FieldArray(conductors.conductor_of_subedge));
  f(l, "conductor_of_node", FieldArray(conductors.conductor_of_node));
  f(l, "conductor_of_piece", FieldArray(conductors.conductor_of_piece));
  f(l, "name", FieldArray(conductors.name, k));
  f(l, "alone", FieldArray(conductors.alone));
  l = "KeptDevice";
  f(l, "outer_class", FieldArray(device.outer_class));
  f(l, "layer", FieldArray(device.layer));
  return files;
}

void WriteStationFiles(const fs::path &dir, const std::map<std::string, std::string> &files)
{
  for (const auto &[name, bytes] : files)
  {
    WriteOutputFile(dir / name,
                    [&](std::ostream &out) { out.write(bytes.data(), bytes.size()); });
  }
}

}  // namespace palace::identv2
