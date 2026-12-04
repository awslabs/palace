// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2ownercellsboxes.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <numbers>
#include <sstream>
#include <string>
#include <utility>

namespace palace::identv2::owners
{

namespace
{

Point3 Sub3(const Point3 &a, const Point3 &b)
{
  return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

double Dot3(const Point3 &a, const Point3 &b)
{
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

Point3 Scale3(double s, const Point3 &a)
{
  return {s * a[0], s * a[1], s * a[2]};
}

Point3 Add3(const Point3 &a, const Point3 &b)
{
  return {a[0] + b[0], a[1] + b[1], a[2] + b[2]};
}

Point2 Sub2(const Point2 &a, const Point2 &b)
{
  return {a[0] - b[0], a[1] - b[1]};
}

double Cross2(const Point2 &a, const Point2 &b)
{
  return a[0] * b[1] - a[1] * b[0];
}

// The signed area of a polygon (shoelace from its first vertex).
double SignedArea(const std::vector<Point2> &P)
{
  double A = 0.0;
  for (std::size_t i = 1; i + 1 < P.size(); i++)
  {
    A += Cross2(Sub2(P[i], P[0]), Sub2(P[i + 1], P[0]));
  }
  return 0.5 * A;
}

std::vector<BoxPlane> AllPlanes(const Box &box,
                                std::vector<std::vector<std::size_t>> &pieces);

int SignOf(double v)
{
  return (v > 0.0) - (v < 0.0);
}

// The crossing of the edge p-q (values vp, vq of opposite signs) with the trace, read from
// its lexicographically smaller end (C27).
Point2 Crossing(const Point2 &p, double vp, const Point2 &q, double vq)
{
  const bool swap = q < p;
  const Point2 &a = swap ? q : p, &b = swap ? p : q;
  const double va = swap ? vq : vp, vb = swap ? vp : vq, r = va / (va - vb);
  return {a[0] + r * (b[0] - a[0]), a[1] + r * (b[1] - a[1])};
}

// One edge of a curved component's boundary walk (cyclic; an edge ends where the next one
// starts): straight, or an arc over the parameter [t0, t1] (an angle about u_mid, or the
// parabola's s), with the side of the trace it lies on (0: on the trace).
struct WalkEdge
{
  Point2 start{}, end{};
  int sign = 0;
  bool arc = false;
  double t0 = 0.0, t1 = 0.0;
};

// The run of a walk's edges on side s (contiguous: the component is convex), from the edge
// after one off that side; empty when no edge lies on side s.
std::vector<WalkEdge> SideRun(const std::vector<WalkEdge> &walk, int s)
{
  const std::size_t n = walk.size();
  std::vector<WalkEdge> run;
  for (std::size_t i = 0; i < n; i++)
  {
    if (walk[i].sign == s && walk[(i + n - 1) % n].sign != s)
    {
      for (std::size_t k = i; walk[k % n].sign == s && run.size() < n; k++)
      {
        run.push_back(walk[k % n]);
      }
      break;
    }
  }
  return run;
}

// The boundary walk of a curved component: its arc through the parameters t (ascending, the
// arc's ends first and last; at(t) its point), each sub-arc's side read at its middle, then
// its chord from the arc's end back to its start, split where its ends' values have
// opposite signs.
template <typename At>
std::vector<WalkEdge> CurvedWalk(const std::vector<double> &t, const At &at,
                                 const FaceLine &L)
{
  std::vector<WalkEdge> walk;
  for (std::size_t i = 0; i + 1 < t.size(); i++)
  {
    walk.push_back({at(t[i]), at(t[i + 1]),
                    SignOf(LineValue(L, at(0.5 * (t[i] + t[i + 1])))), true, t[i],
                    t[i + 1]});
  }
  const Point2 A = at(t.back()), E = at(t.front());
  const double vA = LineValue(L, A), vE = LineValue(L, E);
  if (SignOf(vA) * SignOf(vE) < 0)
  {
    const Point2 X = Crossing(A, vA, E, vE);
    walk.push_back({A, X, SignOf(vA)});
    walk.push_back({X, E, SignOf(vE)});
  }
  else
  {
    walk.push_back({A, E, SignOf(vA) != 0 ? SignOf(vA) : SignOf(vE)});
  }
  return walk;
}

// A side's chord polygon from its run (its edges' starts, then the last edge's end: the
// closing edge lies on the trace), counter-clockwise; empty when degenerate.
std::vector<Point2> RunChord(const std::vector<WalkEdge> &run)
{
  std::vector<Point2> P;
  for (const auto &e : run)
  {
    P.push_back(e.start);
  }
  P.push_back(run.back().end);
  const double A = SignedArea(P);
  if (P.size() < 3 || A == 0.0)
  {
    P.clear();
  }
  else if (A < 0.0)
  {
    std::reverse(P.begin(), P.end());
  }
  return P;
}

// Whether a walk lies wholly on side s (no edge on the other side).
bool WholeOnSide(const std::vector<WalkEdge> &walk, int s)
{
  return std::none_of(walk.begin(), walk.end(),
                      [s](const WalkEdge &e) { return e.sign == -s; });
}

// A circular segment split by a trace: the angles where the trace meets its arc, about
// u_mid (r cos(psi - phi) = -L(c) / w), inside (-beta, beta).
void SplitCircular(const CircularSegment &cs, const FaceLine &L,
                   std::vector<ConvexRegion> &in, std::vector<ConvexRegion> &out)
{
  const Point2 t{-cs.u_mid[1], cs.u_mid[0]};
  auto at = [&](double psi)
  {
    const double c = cs.w * std::cos(psi), s = cs.w * std::sin(psi);
    return Point2{cs.c[0] + c * cs.u_mid[0] + s * t[0],
                  cs.c[1] + c * cs.u_mid[1] + s * t[1]};
  };
  std::vector<double> psi{-cs.beta};
  const double mu = L.m[0] * cs.u_mid[0] + L.m[1] * cs.u_mid[1],
               nu = L.m[0] * t[0] + L.m[1] * t[1], rho = std::hypot(mu, nu);
  const double kappa = (rho > 0.0) ? -LineValue(L, cs.c) / (cs.w * rho) : 2.0;
  if (std::fabs(kappa) < 1.0)
  {
    const double phi = std::atan2(nu, mu), d = std::acos(kappa);
    for (double r : {phi - d, phi + d})
    {
      r = (r > std::numbers::pi)
              ? r - 2.0 * std::numbers::pi
              : ((r <= -std::numbers::pi) ? r + 2.0 * std::numbers::pi : r);
      (r > -cs.beta && r < cs.beta) ? psi.push_back(r) : void();
    }
  }
  std::sort(psi.begin() + 1, psi.end());
  psi.push_back(cs.beta);
  const auto walk = CurvedWalk(psi, at, L);
  for (const int s : {1, -1})
  {
    auto &side = (s > 0) ? in : out;
    if (WholeOnSide(walk, s))
    {
      side.push_back({{}, {cs}, {}});
      return;
    }
    const auto run = SideRun(walk, s);
    if (run.empty())
    {
      continue;
    }
    ConvexRegion r{RunChord(run), {}, {}};
    for (const auto &e : run)
    {
      const double a = 0.5 * (e.t0 + e.t1), ca = std::cos(a), sa = std::sin(a);
      e.arc ? r.circular.push_back(
                  {cs.c,
                   {ca * cs.u_mid[0] + sa * t[0], ca * cs.u_mid[1] + sa * t[1]},
                   cs.w,
                   0.5 * (e.t1 - e.t0)})
            : void();
    }
    side.push_back(std::move(r));
  }
}

// A parabolic segment split by a trace: on its arc x(s) = P + s (Q - P) + s (1 - s) b the
// trace's value is v(s) = v_P + s (m . (Q - P) + m . b) - s^2 (m . b), its roots in (0, 1)
// by the stable formula; a sub-arc [s0, s1] is the segment (x(s0), x(s1), (s1 - s0)^2 b).
void SplitParabolic(const ParabolicSegment &ps, const FaceLine &L,
                    std::vector<ConvexRegion> &in, std::vector<ConvexRegion> &out)
{
  const Point2 d = Sub2(ps.Q, ps.P);
  auto at = [&](double s)
  {
    const double q = s * (1.0 - s);
    return Point2{ps.P[0] + s * d[0] + q * ps.b[0], ps.P[1] + s * d[1] + q * ps.b[1]};
  };
  const double mb = L.m[0] * ps.b[0] + L.m[1] * ps.b[1], a2 = -mb,
               a1 = L.m[0] * d[0] + L.m[1] * d[1] + mb, a0 = LineValue(L, ps.P);
  std::vector<double> s{0.0}, roots;
  if (a2 == 0.0)
  {
    (a1 != 0.0) ? roots.push_back(-a0 / a1) : void();
  }
  else if (const double disc = a1 * a1 - 4.0 * a2 * a0; disc > 0.0)
  {
    const double q = -0.5 * (a1 + std::copysign(std::sqrt(disc), a1));
    roots.push_back(q / a2);
    (q != 0.0) ? roots.push_back(a0 / q) : void();
  }
  for (const double r : roots)
  {
    (r > 0.0 && r < 1.0) ? s.push_back(r) : void();
  }
  std::sort(s.begin() + 1, s.end());
  s.push_back(1.0);
  const auto walk = CurvedWalk(s, at, L);
  for (const int side_sign : {1, -1})
  {
    auto &side = (side_sign > 0) ? in : out;
    if (WholeOnSide(walk, side_sign))
    {
      side.push_back({{}, {}, {ps}});
      return;
    }
    const auto run = SideRun(walk, side_sign);
    if (run.empty())
    {
      continue;
    }
    ConvexRegion r{RunChord(run), {}, {}};
    for (const auto &e : run)
    {
      const double h = (e.t1 - e.t0) * (e.t1 - e.t0);
      e.arc ? r.parabolic.push_back({e.start, e.end, {h * ps.b[0], h * ps.b[1]}}) : void();
    }
    side.push_back(std::move(r));
  }
}

// A chord polygon split by a trace (SplitPolygon, C27); a side with no vertex strictly on
// it is empty; a polygon with every vertex ON the trace goes to the side the half-open rule
// names.
void SplitChord(const std::vector<Point2> &P, const FaceLine &L, bool closed,
                std::vector<ConvexRegion> &in, std::vector<ConvexRegion> &out)
{
  if (P.size() < 3)
  {
    return;
  }
  bool pos = false, neg = false;
  for (const auto &p : P)
  {
    const double v = LineValue(L, p);
    pos = pos || v > 0.0;
    neg = neg || v < 0.0;
  }
  if (!pos && !neg)
  {
    (closed ? in : out).push_back({P, {}, {}});
  }
  else if (!neg || !pos)
  {
    (pos ? in : out).push_back({P, {}, {}});
  }
  else
  {
    auto s = SplitPolygon(P, L);
    (s.plus.size() >= 3) ? in.push_back({std::move(s.plus), {}, {}}) : void();
    (s.minus.size() >= 3) ? out.push_back({std::move(s.minus), {}, {}}) : void();
  }
}

}  // namespace

std::vector<BoxPlane> AxisBoxPlanes(const Box &box)
{
  std::vector<BoxPlane> planes;
  for (int d = 0; box.axis_box && d < 3; d++)
  {
    Point3 up{0.0, 0.0, 0.0}, down{0.0, 0.0, 0.0};
    up[d] = 1.0;
    down[d] = -1.0;
    planes.push_back({box.lo, up, true});
    planes.push_back({box.hi, down, false});
  }
  return planes;
}

std::array<BoxPlane, 4> CellPlanes(const Box &box, const BoxCell &cell)
{
  const Point3 &n = box.normal, &u = cell.direction;
  const Point3 c{n[1] * u[2] - n[2] * u[1], n[2] * u[0] - n[0] * u[2],
                 n[0] * u[1] - n[1] * u[0]};
  const Point3 m = Scale3(1.0 / std::sqrt(Dot3(c, c)), c);
  return {BoxPlane{cell.first, u, true}, BoxPlane{cell.second, Scale3(-1.0, u), false},
          BoxPlane{Add3(cell.first, Scale3(box.distance, m)), Scale3(-1.0, m), true},
          BoxPlane{Sub3(cell.first, Scale3(box.distance, m)), m, true}};
}

PartSplit SplitPart(const FaceFrame &f, const CutPart &part, const BoxPlane &plane)
{
  const FaceLine L = PlaneTrace(f, plane.q, plane.nu);
  std::vector<ConvexRegion> in, out;
  SplitChord(part.region.chord, L, plane.closed, in, out);
  for (const auto &cs : part.region.circular)
  {
    SplitCircular(cs, L, in, out);
  }
  for (const auto &ps : part.region.parabolic)
  {
    SplitParabolic(ps, L, in, out);
  }
  PartSplit r;
  if (out.empty() || in.empty())
  {
    // Wholly on one side: the part itself is its one copy.
    (out.empty() ? r.inside : r.outside).push_back(part);
    return r;
  }
  for (auto &g : in)
  {
    r.inside.push_back({part.owner, part.sign, part.tie, part.tie_other, std::move(g)});
  }
  for (auto &g : out)
  {
    r.outside.push_back({part.owner, part.sign, part.tie, part.tie_other, std::move(g)});
  }
  return r;
}

BoxCopies ClipToBox(std::span<const FaceFrame> frames, std::span<const ElementPart> parts,
                    const Box &box)
{
  BoxCopies r;
  const auto axis = AxisBoxPlanes(box);
  for (const auto &p : parts)
  {
    const FaceFrame &f = frames[p.triangle];
    // keep: the copies still inside every plane so far; a plane's outside copies to drop.
    auto clip =
        [&f](const BoxPlane &plane, std::vector<CutPart> &keep, std::vector<CutPart> &drop)
    {
      std::vector<CutPart> next;
      for (const auto &c : keep)
      {
        auto s = SplitPart(f, c, plane);
        std::move(s.inside.begin(), s.inside.end(), std::back_inserter(next));
        std::move(s.outside.begin(), s.outside.end(), std::back_inserter(drop));
      }
      keep = std::move(next);
    };
    std::vector<CutPart> in{p.cut}, out;
    for (const auto &plane : axis)
    {
      clip(plane, in, out);
    }
    if (!box.cells.empty())
    {
      // The union of the cells: what one cell leaves outside goes on to the next.
      std::vector<CutPart> rest = std::move(in);
      in.clear();
      for (const auto &cell : box.cells)
      {
        std::vector<CutPart> keep = std::move(rest), miss;
        for (const auto &plane : CellPlanes(box, cell))
        {
          clip(plane, keep, miss);
        }
        std::move(keep.begin(), keep.end(), std::back_inserter(in));
        rest = std::move(miss);
      }
      std::move(rest.begin(), rest.end(), std::back_inserter(out));
    }
    for (auto &c : in)
    {
      r.inside.push_back({p.triangle, std::move(c)});
    }
    for (auto &c : out)
    {
      r.outside.push_back({p.triangle, std::move(c)});
    }
  }
  return r;
}

std::vector<ElementPart> UncertifiedParts(const ElementCells &cells)
{
  std::vector<ElementPart> parts;
  for (const auto &leaf : cells.uncertified)
  {
    std::vector<Point2> P(leaf.v.begin(), leaf.v.end());
    (SignedArea(P) < 0.0) ? std::reverse(P.begin(), P.end()) : void();
    parts.push_back({leaf.triangle, {kPartUncertified, 1.0, false, -1, {P, {}, {}}}});
  }
  return parts;
}

void AppendPartSamples(std::span<const ElementPart> parts, std::int32_t box,
                       const PieceRules &rules, std::vector<OwnedSample> &samples)
{
  std::vector<Sample> s;
  for (const auto &p : parts)
  {
    s.clear();
    AppendRegionSamples(p.cut.region, p.cut.sign, rules, s);
    for (const auto &q : s)
    {
      samples.push_back(
          {p.triangle, q.x, q.weight, p.cut.owner, p.cut.tie, p.cut.tie_other, box});
    }
  }
}

CellLedger::CellLedger(int area_exponent, int energy_exponent)
  : area_e(area_exponent), energy_e(energy_exponent)
{
}

ExactAccumulator &CellLedger::At(std::map<Key, ExactAccumulator> &m, const Key &k, int e)
{
  return m.try_emplace(k, e).first->second;
}

void CellLedger::Add(std::span<const OwnedSample> samples,
                     std::span<const std::array<Point2, 3>> roots,
                     std::span<const std::vector<BernsteinDensity>> density)
{
  for (const auto &q : samples)
  {
    At(sums, {q.box, q.owner, -1}, area_e).Add(q.weight);
    q.tie ? At(ties, {q.box, q.owner, q.tie_other}, area_e).Add(q.weight) : void();
    const auto lambda = FaceBarycentric(roots[q.triangle], q.x);
    const auto &rho = density[q.triangle];
    for (std::size_t c = 0; c < rho.size(); c++)
    {
      At(sums, {q.box, q.owner, static_cast<std::int32_t>(c)}, energy_e)
          .Add(q.weight * BernsteinValue(rho[c], lambda));
    }
  }
}

void CellLedger::Merge(const CellLedger &other)
{
  for (const auto &[k, acc] : other.sums)
  {
    At(sums, k, acc.ScaleExponentOf()).Merge(acc);
  }
  for (const auto &[k, acc] : other.ties)
  {
    At(ties, k, acc.ScaleExponentOf()).Merge(acc);
  }
}

double CellLedger::Area(std::int32_t box, std::int32_t label) const
{
  const auto it = sums.find({box, label, -1});
  return (it == sums.end()) ? 0.0 : it->second.Value();
}

double CellLedger::Energy(std::int32_t box, std::int32_t label, std::int32_t channel) const
{
  const auto it = sums.find({box, label, channel});
  return (it == sums.end()) ? 0.0 : it->second.Value();
}

double CellLedger::TieArea(std::int32_t box, std::int32_t owner, std::int32_t other) const
{
  const auto it = ties.find({box, owner, other});
  return (it == ties.end()) ? 0.0 : it->second.Value();
}

std::vector<std::int32_t> CellLedger::Labels(std::int32_t box) const
{
  std::vector<std::int32_t> labels;
  for (const auto &[k, acc] : sums)
  {
    (std::get<0>(k) == box && (labels.empty() || labels.back() != std::get<1>(k)))
        ? labels.push_back(std::get<1>(k))
        : void();
  }
  return labels;
}

void NoteCopies(const BoxCopies &copies, BoxCrossing &crossing)
{
  // Marked by the copies of positive sign: a subtracted copy (NOTES W12) marks nothing.
  for (const auto &p : copies.inside)
  {
    (p.cut.sign > 0.0) ? void(crossing.marks[p.cut.owner][0] = true) : void();
  }
  for (const auto &p : copies.outside)
  {
    (p.cut.sign > 0.0) ? void(crossing.marks[p.cut.owner][1] = true) : void();
  }
}

std::vector<std::int32_t> Straddling(const BoxCrossing &crossing)
{
  std::vector<std::int32_t> owners;
  for (const auto &[o, m] : crossing.marks)
  {
    (o >= 0 && m[0] && m[1]) ? owners.push_back(o) : void();
  }
  return owners;
}

std::vector<double> GammaNearBoxFaces(const OwnerGeometry &g, const Box &box)
{
  std::vector<std::vector<std::size_t>> pieces;
  const auto planes = AllPlanes(box, pieces);
  std::vector<std::vector<double>> terms(g.keys.size());
  for (const auto &s : g.segments)
  {
    const Point3 d = Sub3(s.b, s.a);
    std::vector<std::pair<double, double>> runs;
    for (const auto &piece : pieces)
    {
      for (const auto i : piece)
      {
        // Each condition h0 + tau h1 > 0 on the segment's parameter tau in [0, 1].
        double lo = 0.0, hi = 1.0;
        auto keep = [&lo, &hi](double h0, double h1)
        {
          (h1 == 0.0) ? ((h0 <= 0.0) ? void(hi = -1.0) : void())
                      : ((h1 > 0.0) ? void(lo = std::max(lo, -h0 / h1))
                                    : void(hi = std::min(hi, -h0 / h1)));
        };
        for (const auto j : piece)
        {
          const double f0 = Dot3(planes[j].nu, Sub3(s.a, planes[j].q)),
                       f1 = Dot3(planes[j].nu, d);
          (j == i) ? (keep(g.R + f0, f1), keep(g.R - f0, -f1)) : keep(g.R + f0, f1);
        }
        if (hi > lo)
        {
          runs.emplace_back(lo, hi);
        }
      }
    }
    std::sort(runs.begin(), runs.end());
    const double L = std::sqrt(Dot3(d, d));
    for (std::size_t k = 0; k < runs.size();)
    {
      double a = runs[k].first, b = runs[k].second;
      for (k++; k < runs.size() && runs[k].first <= b; k++)
      {
        b = std::max(b, runs[k].second);
      }
      terms[s.owner].push_back((b - a) * L);
    }
  }
  std::vector<double> length;
  for (const auto &t : terms)
  {
    length.push_back(ExactSum(t));
  }
  return length;
}

namespace
{

// The planes of a box in order (AxisBoxPlanes, then each cell's CellPlanes) and its convex
// pieces as lists of plane indices (the axis box with each cell, or the axis box alone).
std::vector<BoxPlane> AllPlanes(const Box &box,
                                std::vector<std::vector<std::size_t>> &pieces)
{
  auto planes = AxisBoxPlanes(box);
  const std::size_t n_axis = planes.size();
  std::vector<std::size_t> axis(n_axis);
  for (std::size_t i = 0; i < n_axis; i++)
  {
    axis[i] = i;
  }
  for (const auto &cell : box.cells)
  {
    pieces.push_back(axis);
    for (const auto &plane : CellPlanes(box, cell))
    {
      pieces.back().push_back(planes.size());
      planes.push_back(plane);
    }
  }
  box.cells.empty() ? pieces.push_back(axis) : void();
  return planes;
}

// l_B(x): the in-box fraction of the station's interval at offset x, over the union of the
// pieces' intervals (plan faces only: plan[i] true).
double InBoxFraction(const SectionStation &st, const std::vector<BoxPlane> &planes,
                     const std::vector<std::vector<std::size_t>> &pieces,
                     const std::vector<bool> &plan, double x)
{
  std::vector<std::pair<double, double>> runs;
  for (const auto &piece : pieces)
  {
    double lo = -0.5 * st.w, hi = 0.5 * st.w;
    for (const auto i : piece)
    {
      if (!plan[i])
      {
        continue;
      }
      const auto &pl = planes[i];
      const double h0 = Dot3(pl.nu, Sub3(st.p, pl.q)) + x * Dot3(pl.nu, st.n),
                   h1 = Dot3(pl.nu, st.t);
      (h1 == 0.0) ? ((h0 < 0.0 || (h0 == 0.0 && !pl.closed)) ? void(hi = lo) : void())
                  : ((h1 > 0.0) ? void(lo = std::max(lo, -h0 / h1))
                                : void(hi = std::min(hi, -h0 / h1)));
    }
    if (hi > lo)
    {
      runs.emplace_back(lo, hi);
    }
  }
  std::sort(runs.begin(), runs.end());
  std::vector<double> len;
  for (std::size_t k = 0; k < runs.size();)
  {
    double a = runs[k].first, b = runs[k].second;
    for (k++; k < runs.size() && runs[k].first <= b; k++)
    {
      b = std::max(b, runs[k].second);
    }
    len.push_back(b - a);
  }
  return ExactSum(len) / st.w;
}

}  // namespace

SectionBoxPart StationBoxPart(const SectionStation &st, const Box &box, double delta)
{
  SectionBoxPart part;
  std::vector<std::vector<std::size_t>> pieces;
  const auto planes = AllPlanes(box, pieces);
  std::vector<bool> plan(planes.size(), false);
  // The trace lines s = A + B x of the interval's ends and the plan faces, and the steps.
  std::vector<std::pair<double, double>> lines{{-0.5 * st.w, 0.0}, {0.5 * st.w, 0.0}};
  std::vector<double> kinks{st.a, st.b};
  part.zc0 = st.z0;
  part.zc1 = st.z1;
  for (std::size_t i = 0; i < planes.size(); i++)
  {
    const auto &pl = planes[i];
    const double nt = Dot3(pl.nu, st.t), nn = Dot3(pl.nu, st.n), nz = Dot3(pl.nu, st.z),
                 h = Dot3(pl.nu, Sub3(st.p, pl.q));
    FaceClass c = FaceClass::kZ;
    bool meets = false;
    if (nz == 0.0)
    {
      plan[i] = true;
      c = ((st.b - st.a) * std::fabs(nn) <= delta * std::fabs(nt)) ? FaceClass::kAcross
          : (st.w * std::fabs(nt) <= delta * std::fabs(nn))        ? FaceClass::kAlong
                                                                   : FaceClass::kOblique;
      double lo = h, hi = h;
      for (const double s : {-0.5 * st.w, 0.5 * st.w})
      {
        for (const double x : {st.a, st.b})
        {
          lo = std::min(lo, h + s * nt + x * nn);
          hi = std::max(hi, h + s * nt + x * nn);
        }
      }
      meets = lo < 0.0 && hi > 0.0;
      if (nt != 0.0)
      {
        lines.emplace_back(-h / nt, -nn / nt);
      }
      else
      {
        kinks.push_back(-h / nn);
      }
      meets ? void(part.station_class = std::max(part.station_class, c)) : void();
    }
    else if (nt == 0.0 && nn == 0.0)
    {
      // A Z face: h + zeta nz > 0 bounds the height zeta from below (nz > 0) or above.
      const double bound = -h / nz;
      (nz > 0.0) ? void(part.zc0 = std::max(part.zc0, bound))
                 : void(part.zc1 = std::min(part.zc1, bound));
      meets = bound > st.z0 && bound < st.z1;
      meets ? void(part.station_class = std::max(part.station_class, FaceClass::kAlong))
            : void();
    }
    else
    {
      part.off_axes = true;
    }
    part.classes.push_back(c);
    part.meets.push_back(meets);
  }
  if (part.off_axes || part.zc1 <= part.zc0)
  {
    return part;
  }
  for (std::size_t i = 0; i < lines.size(); i++)
  {
    for (std::size_t j = i + 1; j < lines.size(); j++)
    {
      const auto &[A1, B1] = lines[i];
      const auto &[A2, B2] = lines[j];
      (B1 != B2) ? kinks.push_back((A2 - A1) / (B1 - B2)) : void();
    }
  }
  std::erase_if(kinks, [&st](double x) { return !(x >= st.a && x <= st.b); });
  std::sort(kinks.begin(), kinks.end());
  kinks.erase(std::unique(kinks.begin(), kinks.end()), kinks.end());
  for (std::size_t k = 0; k + 1 < kinks.size(); k++)
  {
    const double x0 = kinks[k], x1 = kinks[k + 1], xa = x0 + 0.25 * (x1 - x0),
                 xb = x0 + 0.75 * (x1 - x0);
    const double la = InBoxFraction(st, planes, pieces, plan, xa),
                 lb = InBoxFraction(st, planes, pieces, plan, xb);
    if (la == 0.0 && lb == 0.0)
    {
      continue;
    }
    const double beta = (lb - la) / (xb - xa);
    part.pieces.push_back({x0, x1, la - beta * xa, beta});
  }
  return part;
}

double StationBoxValue(const SectionBoxPart &part, std::span<const double> E0,
                       std::span<const double> E1)
{
  std::vector<double> terms;
  for (std::size_t j = 0; j < part.pieces.size(); j++)
  {
    terms.push_back(part.pieces[j].alpha * E0[j]);
    terms.push_back(part.pieces[j].beta * E1[j]);
  }
  return ExactSum(terms);
}

double StationShare(const SectionBoxPart &part, const SectionStation &st)
{
  std::vector<double> terms;
  for (const auto &q : part.pieces)
  {
    terms.push_back(q.alpha * (q.x1 - q.x0));
    terms.push_back(0.5 * q.beta * (q.x1 - q.x0) * (q.x1 + q.x0));
  }
  return ExactSum(terms) / (st.b - st.a);
}

StationOwners ReadStations(const StationListColumns &st,
                           std::span<const OwnerRecord> owners,
                           std::span<const KeptChain> chains, double nm_per_unit)
{
  StationOwners r;
  const std::size_t n = st.s_lo.size();
  r.owner.assign(n, -1);
  auto stop = [&r](const std::string &what)
  {
    r.stop = {false, std::string(kStopStationCellSpan), what};
    return r;
  };
  auto at = [&st](std::size_t i)
  {
    std::ostringstream m;
    m.precision(17);
    m << "station " << i << " on chain " << st.chain[i];
    return m.str();
  };
  // Each claim's section owner: the one T1 owner whose provenance holds it.
  std::map<std::int32_t, std::int32_t> holder;
  for (std::size_t o = 0; o < owners.size(); o++)
  {
    for (const auto c : owners[o].prov)
    {
      if (owners[o].tier == Tier::kSectionHome && !holder.emplace(c, o).second)
      {
        return stop("claim " + std::to_string(c) + " is held by two section owners (rows " +
                    std::to_string(holder[c]) + ", " + std::to_string(o) + ")");
      }
    }
  }
  std::map<std::int32_t, std::vector<std::size_t>> rows;
  std::map<std::int32_t, std::int32_t> owner_of, stretch_of;
  for (std::size_t i = 0; i < n; i++)
  {
    if (st.claim_kind[i] != 0)
    {
      continue;
    }
    const auto h = holder.find(st.claim[i]);
    if (h == holder.end())
    {
      return stop(at(i) + ": its claim " + std::to_string(st.claim[i]) +
                  " is held by no section owner");
    }
    const auto o = owner_of.emplace(st.stretch[i], h->second).first->second;
    const auto s = stretch_of.emplace(h->second, st.stretch[i]).first->second;
    if (o != h->second || s != st.stretch[i])
    {
      return stop(at(i) + ": its stretch " + std::to_string(st.stretch[i]) +
                  " and owner row " + std::to_string(h->second) + " are not one to one");
    }
    r.owner[i] = h->second;
    rows[st.stretch[i]].push_back(i);
  }
  for (auto &[stretch, rs] : rows)
  {
    std::sort(rs.begin(), rs.end(), [&st](std::size_t i, std::size_t j)
              { return st.s_lo[i] < st.s_lo[j] || (st.s_lo[i] == st.s_lo[j] && i < j); });
    std::vector<double> weights;
    for (std::size_t k = 0; k < rs.size(); k++)
    {
      const auto i = rs[k];
      if (!(st.s_hi[i] > st.s_lo[i]))
      {
        return stop(at(i) + ": its weight is not positive (" +
                    std::to_string((st.s_hi[i] - st.s_lo[i]) * nm_per_unit) + " nm)");
      }
      if (k + 1 < rs.size() && st.s_hi[i] != st.s_lo[rs[k + 1]])
      {
        std::ostringstream m;
        m << at(i) << ": its s_hi and station " << rs[k + 1] << "'s s_lo differ by "
          << (st.s_lo[rs[k + 1]] - st.s_hi[i]) * nm_per_unit << " nm";
        return stop(m.str());
      }
      weights.push_back(st.s_hi[i] - st.s_lo[i]);
    }
    const auto &owner = owners[owner_of[stretch]];
    const double L = owner.whole_loop ? chains[owner.spans.front().chain].length : 0.0,
                 sum = owner.whole_loop ? ExactSum(weights) : 0.0;
    if (owner.whole_loop && !(std::fabs(sum - L) <= kLengthSumRelativeBar * L))
    {
      std::ostringstream m;
      m << at(rs.front()) << ": the whole loop's weights sum to " << sum * nm_per_unit
        << " nm against its length " << L * nm_per_unit << " nm";
      return stop(m.str());
    }
  }
  return r;
}

StationGeometry
StationOwnerGeometry(std::span<const OwnerRecord> owners, std::span<const KeptChain> chains,
                     std::int32_t owner_row, const StationCellColumns &stations,
                     std::span<const std::int64_t> owner_stations, double R, double delta)
{
  std::vector<OwnerRecord> records;
  std::vector<std::int32_t> position;
  for (std::size_t o = 0; o < owners.size(); o++)
  {
    (static_cast<std::int32_t>(o) != owner_row)
        ? (records.push_back(owners[o]), position.push_back(-1))
        : void();
  }
  const OwnerRecord &own = owners[owner_row];
  const std::int32_t c = own.spans.front().chain;
  const KeptChain &chain = chains[c];
  for (std::size_t k = 0; k < owner_stations.size(); k++)
  {
    const auto i = owner_stations[k];
    // The owner's own span ends outside (bit copies), the cells' ends inside.
    double t0 = (k == 0 && !own.whole_loop) ? own.spans.front().t0 : stations.s_lo[i],
           t1 = (k + 1 == owner_stations.size() && !own.whole_loop) ? own.spans.back().t1
                                                                    : stations.s_hi[i];
    chain.closed ? void((t0 = NonNegativeRemainder(t0, chain.length),
                         t1 = NonNegativeRemainder(t1, chain.length)))
                 : void();
    OwnerRecord s;
    s.spans.push_back({c, t0, t1});
    s.owner_id = i;
    records.push_back(std::move(s));
    position.push_back(static_cast<std::int32_t>(k));
  }
  std::vector<OwnerKey> keys;
  for (const auto &r : records)
  {
    keys.push_back(CanonicalKey(r, chains));
  }
  const CanonicalOrder order = OrderOwners(keys);
  StationGeometry sg;
  sg.stop = order.stop;
  sg.g.chains.assign(chains.begin(), chains.end());
  sg.g.segments = BuildOwnerSegments(records, chains, order);
  sg.g.keys.resize(keys.size());
  sg.station.resize(keys.size());
  for (std::size_t r = 0; r < keys.size(); r++)
  {
    sg.g.keys[order.index[r]] = keys[r];
    sg.station[order.index[r]] = position[r];
  }
  sg.g.R = R;
  sg.g.delta = delta;
  return sg;
}

std::vector<ElementPart> FootCellParts(const ElementCells &cells, const StationGeometry &sg,
                                       const OwnerRecord &owner, const KeptChain &chain,
                                       const StationCellColumns &stations,
                                       std::span<const std::int64_t> owner_stations,
                                       const SubStretchColumns &subs,
                                       std::span<const std::int64_t> owner_subs)
{
  auto label = [&sg](std::int32_t k) { return (k >= 0) ? sg.station[k] : -1; };
  std::vector<ElementPart> parts;
  for (const auto &p : cells.parts)
  {
    if (p.cut.owner >= 0 && sg.station[p.cut.owner] >= 0)
    {
      parts.push_back(p);
      parts.back().cut.owner = label(p.cut.owner);
      parts.back().cut.tie_other = label(p.cut.tie_other);
    }
  }
  std::map<std::int64_t, std::int32_t> position;
  for (std::size_t k = 0; k < owner_stations.size(); k++)
  {
    position[owner_stations[k]] = static_cast<std::int32_t>(k);
  }
  // The kept nodes that end a cell (by the integer) and the chain ends of the owner's span:
  // per node, the positions of the cell ending there and of the cell starting there.
  std::map<std::int32_t, std::array<std::int32_t, 2>> nodes;
  auto note = [&nodes](std::int32_t v, int side, std::int32_t k)
  { nodes.try_emplace(v, std::array<std::int32_t, 2>{-1, -1}).first->second[side] = k; };
  for (const auto r : owner_subs)
  {
    (subs.ev_node0[r] >= 0) ? note(subs.ev_node0[r], 1, position[subs.station0[r]])
                            : void();
    (subs.ev_node1[r] >= 0)
        ? note(subs.ev_node1[r], 0, position[subs.station0[r] + subs.n_cells[r] - 1])
        : void();
  }
  const auto n = static_cast<std::int32_t>(chain.x.size());
  const auto last = static_cast<std::int32_t>(owner_stations.size()) - 1;
  if (!chain.closed && !owner.whole_loop)
  {
    (owner.spans.front().t0 == chain.xi.front()) ? note(0, 1, 0) : void();
    (owner.spans.back().t1 == chain.xi.back()) ? note(n - 1, 0, last) : void();
  }
  const std::int32_t c = owner.spans.front().chain;
  for (const auto &[v, side] : nodes)
  {
    const bool end = !chain.closed && (v == 0 || v == n - 1);
    Foot f;
    f.chain = c;
    f.kept_node = v;
    f.s = chain.xi[v];
    f.kind = end ? FootKind::kChainEnd : FootKind::kKeptNode;
    f.turn = end ? 0 : TurnSign(chain, v);
    f.x = chain.x[v];
    const auto cell = FootCell(f, chain, stations, owner_stations, subs, owner_subs);
    if (cell == kFootCellNone)
    {
      continue;
    }
    const std::int32_t to = (cell == kFootCellWedge) ? kPartWedge : position[cell];
    // The cell ending at v gives its points beyond v along u_in, the cell starting at v its
    // points before v along u_out.
    const std::size_t pieces = PieceCount(chain);
    for (int s = 0; s < 2; s++)
    {
      const auto k = static_cast<std::size_t>((s == 0) ? (v + n - 1) % n : v);
      if (side[s] < 0 || k >= pieces)
      {
        continue;
      }
      const Point3 u = PieceDirection(chain, k, true);
      const BoxPlane plane{chain.x[v], (s == 0) ? u : Scale3(-1.0, u), true};
      std::vector<ElementPart> next;
      for (const auto &p : parts)
      {
        if (p.cut.owner != side[s])
        {
          next.push_back(p);
          continue;
        }
        auto split = SplitPart(cells.frames[p.triangle], p.cut, plane);
        for (auto &q : split.inside)
        {
          q.owner = to;
          next.push_back({p.triangle, std::move(q)});
        }
        for (auto &q : split.outside)
        {
          next.push_back({p.triangle, std::move(q)});
        }
      }
      parts = std::move(next);
    }
  }
  return parts;
}

}  // namespace palace::identv2::owners
