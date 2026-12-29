// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, THE FOLD DECISION (worker A from the shared tip on; its
// form the fold-pin lane's page): the flood, the cut, the branches, the frame, the reading
// and the classes [base 12 classify.py:244-423; design note 7].

#include "identificationv2fold.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <exception>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include "identificationv2foldframe.hpp"
#include "identificationv2sitesfold.hpp"
#include "identificationv2spread.hpp"
#include "identificationv2statement.hpp"

namespace palace::identv2
{

namespace
{

using namespace sites_fold;

// THE ARITHMETIC (FOLD-PIN A1-A2; this unit is compiled with contraction off): a dot
// product summed x, then y, then z; |v| = sqrt(v . v); a unit vector a division per
// component; Python's two-argument max and min (the first operand unless the second is
// strictly larger or smaller), as foldpin.py writes them.
double Dot(const Point3 &u, const Point3 &v)
{
  return (u[0] * v[0] + u[1] * v[1]) + u[2] * v[2];
}
Point3 Sub(const Point3 &u, const Point3 &v)
{
  return {u[0] - v[0], u[1] - v[1], u[2] - v[2]};
}
double Norm(const Point3 &u)
{
  return std::sqrt(Dot(u, u));
}
Point3 Cross(const Point3 &u, const Point3 &v)
{
  return {u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]};
}
double PyMax(double a, double b)
{
  return (b > a) ? b : a;
}
double PyMin(double a, double b)
{
  return (b < a) ? b : a;
}
// THE FOLD's GUARD (FOLD-PIN G1-G6; foldpin.Reading): gL = the filter's tolerance
// 4096 eps (X + R), gA = gL / (R / 8). A decision is handed its guard g (the error field
// the page carries beside the quantity) and reads a value within g of its threshold as
// exact arithmetic reads it there; each site keeps its margins mu = |value - threshold| / g
// (the largest inside, the smallest outside, the count inside: FOLD-PIN K2).
class FoldGuard
{
public:
  FoldGuard(double X, double R) : gL(FilterTolerance(X, R)), gA(gL / (R / 8.0)) {}
  const double gL, gA;
  int branch = 0;  // FP-BRANCH (a diagnostic, page S6c)

  bool Note(SiteRef site, double mu)
  {
    auto [it, fresh] = margins_.try_emplace(std::string(site.Info().call));
    FoldMargin &a = it->second;
    if (fresh)
    {
      a = {it->first, -1.0, std::numeric_limits<double>::infinity(), 0};
    }
    if (mu <= 1.0)
    {
      a.inside_max = PyMax(a.inside_max, mu);
      a.inside++;
    }
    else
    {
      a.outside_min = PyMin(a.outside_min, mu);
    }
    return mu <= 1.0;
  }
  bool Near(SiteRef site, double a, double b, double g)
  {
    return Note(site, std::abs(a - b) / g);
  }
  // FP-DIR, FP-SENSE, FP-NORM: a component within g of 0 reads 0 and the next decides; 0
  // when every component does.
  int LexSign(SiteRef site, const Point3 &w, double g)
  {
    for (const double c : w)
    {
      if (!Near(site, c, 0.0, g))
      {
        return (c > 0.0) ? 1 : -1;
      }
    }
    return 0;
  }
  // FP-AXIS, FP-NAXIS: the first axis (x, y, z) whose |d_k| lies within g of the smallest.
  int Axis(SiteRef site, const Point3 &d, double g)
  {
    const Point3 a = {std::abs(d[0]), std::abs(d[1]), std::abs(d[2])};
    Point3 srt = a;
    std::sort(srt.begin(), srt.end());
    const double lo = PyMin(PyMin(a[0], a[1]), a[2]);
    Note(site, (srt[1] - srt[0]) / g);
    return (a[0] - lo <= g) ? 0 : ((a[1] - lo <= g) ? 1 : 2);
  }
  // The margins by site name (the goldens' sorted keys).
  std::vector<FoldMargin> Margins() const
  {
    std::vector<FoldMargin> out;
    for (const auto &[site, m] : margins_)
    {
      out.push_back(m);
    }
    return out;
  }
  // A reading carried on from the state another guard of the same X and R had reached
  // (its branch count and its Margins()): every later Note continues from there.
  void Restore(int branch_so_far, const std::vector<FoldMargin> &margins)
  {
    branch = branch_so_far;
    margins_.clear();
    for (const FoldMargin &m : margins)
    {
      margins_[m.site] = m;
    }
  }

private:
  std::map<std::string, FoldMargin> margins_;
};

// A section node (FOLD-PIN S2c, G5): its position, its error e and its ORIGIN, carried
// through the walks: 'v' a vertex read on the plane (its node), 's' a side cut (the side's
// two nodes, ascending; M's is the edge's own side), 'c' a clipped end (none).
struct Origin
{
  char kind = 'c';
  std::int64_t a = -1, b = -1;
  auto operator<=>(const Origin &) const = default;
};
struct SNode
{
  Point3 x{};
  double e = 0.0;
  Origin o{};
};
// Python's order of (point, e, origin) tuples (sorted(...) in foldpin.py): the point
// lexicographically (by ==, then <), then e, then the origin.
bool NodeLess(const SNode &p, const SNode &q)
{
  if (p.x != q.x)
  {
    return std::lexicographical_compare(p.x.begin(), p.x.end(), q.x.begin(), q.x.end());
  }
  return (p.e != q.e) ? p.e < q.e : p.o < q.o;
}
// A kept segment (S4): its two ends in NodeLess order.
struct Segment
{
  SNode A, B;
};

// THE FLOOD's SURFACE (FOLD-PIN I2, S2d): its triangles (welded node ids; positions in the
// classification's list kept in tri_id), per sub-edge the surface triangles holding it in
// incidence order, per surface triangle its sub-edges, and per node the surface triangles
// whose polygon holds it (S2b's fan, S2d): three CSR tables.
struct Csr
{
  std::vector<std::size_t> off{0}, val;
  std::span<const std::size_t> Row(std::size_t i) const
  {
    return {val.data() + off[i], off[i + 1] - off[i]};
  }
};
struct Surface
{
  const std::vector<Point3> *node = nullptr;
  std::vector<std::array<std::int64_t, 3>> tri;
  std::vector<std::size_t> tri_id;
  const std::vector<std::array<std::int64_t, 2>> *sub = nullptr;
  Csr sub_tri, tri_sub, fan;
  std::vector<std::uint32_t> stamp;  // the flood's seen set, by edge (S2)
  std::uint32_t generation = 0;
};

// A CSR from (row, value) pairs given in value order per row: rows in increasing order.
Csr CsrOf(std::size_t rows, const std::vector<std::pair<std::size_t, std::size_t>> &pairs)
{
  Csr c;
  c.off.assign(rows + 1, 0);
  for (const auto &[r, v] : pairs)
  {
    c.off[r + 1]++;
  }
  for (std::size_t r = 0; r < rows; r++)
  {
    c.off[r + 1] += c.off[r];
  }
  c.val.resize(pairs.size());
  std::vector<std::size_t> next(c.off.begin(), c.off.end() - 1);
  for (const auto &[r, v] : pairs)
  {
    c.val[next[r]++] = v;
  }
  return c;
}

// The surface triangles holding each sub-edge (incidence order), each triangle's sub-edges
// (increasing) and the fan: per node the triangles whose polygon holds it (increasing).
void FillSurfaceTables(Surface &s, const std::vector<std::int64_t> &off,
                       const std::vector<std::int64_t> &val,
                       const std::vector<std::int64_t> &pos, std::size_t nodes)
{
  const std::size_t n_sub = s.sub->size(), n_tri = s.tri.size();
  std::vector<std::pair<std::size_t, std::size_t>> sub_tri, tri_sub, fan;
  for (std::size_t e = 0; e < n_sub; e++)
  {
    for (auto k = off[e]; k < off[e + 1]; k++)
    {
      if (const auto t = pos[val[k]]; t >= 0)
      {
        sub_tri.emplace_back(e, t);
        tri_sub.emplace_back(t, e);
      }
    }
  }
  s.sub_tri = CsrOf(n_sub, sub_tri);
  s.tri_sub = CsrOf(n_tri, tri_sub);
  std::vector<std::int64_t> ids;
  for (std::size_t t = 0; t < n_tri; t++)
  {
    ids.clear();
    for (const std::size_t e : s.tri_sub.Row(t))
    {
      ids.insert(ids.end(), (*s.sub)[e].begin(), (*s.sub)[e].end());
    }
    std::sort(ids.begin(), ids.end());
    ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
    for (const auto i : ids)
    {
      fan.emplace_back(i, t);
    }
  }
  s.fan = CsrOf(nodes, fan);
  s.stamp.assign(n_tri, 0);
}

// The surface of the triangles of tri flagged by keep (every one when keep is empty), with
// the CSR (off, val) of the sub-edges subs into tri (P1's edge_tri or surface_edge_tri).
Surface MakeSurface(const std::vector<Point3> &node,
                    const std::vector<std::array<std::int64_t, 3>> &tri,
                    const std::vector<std::array<std::int64_t, 2>> &subs,
                    const std::vector<std::int64_t> &off,
                    const std::vector<std::int64_t> &val,
                    const std::vector<std::uint8_t> &keep)
{
  Surface s;
  s.node = &node;
  s.sub = &subs;
  std::vector<std::int64_t> pos(tri.size(), -1);
  for (std::size_t t = 0; t < tri.size(); t++)
  {
    if (keep.empty() || keep[t])
    {
      pos[t] = static_cast<std::int64_t>(s.tri.size());
      s.tri.push_back(tri[t]);
      s.tri_id.push_back(t);
    }
  }
  FillSurfaceTables(s, off, val, pos, node.size());
  return s;
}

// A NAMED STOP OF THE FORM (FOLD-PIN S2c (3), S2d; foldpin.FormStop): an internal
// assertion, never a class (FoldFormStop: the seam stops every process by name); the
// edge's reading adds its two end nodes (DecideFolds).
[[noreturn]] void FormStop(const std::string &site, const std::string &what)
{
  throw FoldFormStop("identification v2 fold: the form stops at " + site + ": " + what);
}

// D1 (foldpin.poly_of): surface triangle t as the polygon of its subdivided sides, its
// nodes in t's own order (the first corner, the nodes inside side 0-1 along it, the second
// corner,
// ...) from its sub-edges; three sub-edges: its corners.
std::vector<std::int64_t> PolygonOf(const Surface &s, std::size_t t)
{
  const auto &c = s.tri[t];
  const auto subs = s.tri_sub.Row(t);
  if (subs.size() == 3)
  {
    return {c[0], c[1], c[2]};
  }
  std::map<std::int64_t, std::vector<std::int64_t>> nb;
  for (const std::size_t e : subs)
  {
    nb[(*s.sub)[e][0]].push_back((*s.sub)[e][1]);
    nb[(*s.sub)[e][1]].push_back((*s.sub)[e][0]);
  }
  const bool cycle =
      std::all_of(nb.begin(), nb.end(), [](const auto &v) { return v.second.size() == 2; });
  if (!cycle || !nb.count(c[0]) || !nb.count(c[1]) || !nb.count(c[2]))
  {
    FormStop("FP-POLY", "the sub-edges are not one cycle through the corners");
  }
  const auto corner = [&](std::int64_t i) { return i == c[0] || i == c[1] || i == c[2]; };
  std::vector<std::int64_t> poly{c[0]}, run;
  for (std::size_t k = 0; k < 3; k++)
  {
    for (const std::int64_t w :
         nb[c[k]])  // the run from corner k that ends at corner k + 1
    {
      run.assign(1, w);
      for (std::int64_t prev = c[k]; !corner(run.back());)
      {
        const auto &n = nb[run.back()];
        const std::int64_t next = (n[0] != prev) ? n[0] : n[1];
        prev = run.back();
        run.push_back(next);
      }
      if (run.back() == c[(k + 1) % 3])
      {
        break;
      }
    }
    poly.insert(poly.end(), run.begin(), run.end());
  }
  if (poly.back() != c[0] || poly.size() - 1 != subs.size())
  {
    FormStop("FP-POLY", "the polygon does not close through the corners in order");
  }
  poly.pop_back();
  return poly;
}

// The edge's cut plane (S1): M, the unit normal d, its guard g_d and D (= R + sqrt 2 R).
struct CutPlane
{
  FoldGuard &g;
  Point3 M, d;
  double gd, D;
};

// S3's side cut of the side (j, k), its ends in Python's order of the (P, h, eh) tuples:
// x = A + t (B - A), t = h_A / (h_A - h_B); its error G5; its origin the side's two nodes.
SNode SideCut(const CutPlane &c, const Point3 &Pj, double hj, double ej, std::int64_t ij,
              const Point3 &Pk, double hk, double ek, std::int64_t ik)
{
  const bool swap =
      (Pj != Pk) ? std::lexicographical_compare(Pk.begin(), Pk.end(), Pj.begin(), Pj.end())
                 : ((hj != hk) ? hk < hj : ek < ej);
  const Point3 &A = swap ? Pk : Pj, &B = swap ? Pj : Pk;
  const double hA = swap ? hk : hj, hB = swap ? hj : hk, eA = swap ? ek : ej,
               eB = swap ? ej : ek;
  const double t = hA / (hA - hB);
  SNode x;
  x.x = {A[0] + t * (B[0] - A[0]), A[1] + t * (B[1] - A[1]), A[2] + t * (B[2] - A[2])};
  x.e = c.g.gL + Norm(Sub(B, A)) * PyMax(eA, eB) / std::abs(hA - hB);
  x.o = {'s', std::min(ij, ik), std::max(ij, ik)};
  return x;
}

// S3's points of a polygon of n nodes (n = 3: a triangle) from its decided h: for j = 0 ..
// n - 1 and k = j + 1 (mod n): a node on the plane (error gL, origin the node), else a side
// whose ends lie strictly apart (SideCut).
std::vector<SNode> CutPoints(const CutPlane &c, const std::vector<Point3> &P,
                             const std::vector<std::int64_t> &ids,
                             std::span<const double> h, std::span<const double> eh)
{
  std::vector<SNode> sec;
  for (std::size_t j = 0, n = P.size(); j < n; j++)
  {
    const std::size_t k = (j + 1) % n;
    if (h[j] == 0.0)
    {
      sec.push_back({P[j], c.g.gL, {'v', ids[j], -1}});
    }
    else if ((h[j] < 0.0 && 0.0 < h[k]) || (h[k] < 0.0 && 0.0 < h[j]))
    {
      sec.push_back(SideCut(c, P[j], h[j], eh[j], ids[j], P[k], h[k], eh[k], ids[k]));
    }
  }
  return sec;
}

// foldpin._cut_pin (S3; a triangle whose sides P1 did not split): per corner h = (P - M) .
// d with its error eh = gL + |P - M| g_d, FP-SIDE reading h = 0 within eh; the points in
// corner order (a corner on the plane, a side cut), on += the corners on the plane; all
// three on the plane: FP-COPLANAR, no segment (FP-R8 (2)).
std::vector<SNode> CutPin(CutPlane &c, const std::vector<Point3> &P,
                          const std::vector<std::int64_t> &ids,
                          std::vector<std::size_t> &on)
{
  std::array<double, 3> h, eh;
  for (std::size_t j = 0; j < 3; j++)
  {
    const Point3 w = Sub(P[j], c.M);
    const double hj = Dot(w, c.d), ej = c.g.gL + Norm(w) * c.gd;
    h[j] = c.g.Near(kFP_SIDE, hj, 0.0, ej) ? 0.0 : hj;
    eh[j] = ej;
  }
  for (std::size_t j = 0; j < 3; j++)
  {
    if (h[j] == 0.0)
    {
      on.push_back(j);
    }
  }
  std::vector<SNode> sec = CutPoints(c, P, ids, h, eh);
  if (sec.size() == 3)
  {
    c.g.Note(kFP_COPLANAR, 0.0);
    return {};
  }
  return sec;
}

using Piece = std::array<SNode, 2>;

// foldpin._pieces (S2d): two points: one segment; every node on the plane: FP-COPLANAR,
// nothing; more: one run of consecutive polygon nodes on the plane (a side lying in it) and
// its consecutive pairs; any other pattern: the stop FP-POLY.
std::vector<Piece> Pieces(CutPlane &c, const std::vector<SNode> &sec,
                          const std::vector<std::size_t> &z, std::size_t n)
{
  if (z.size() == n)
  {
    c.g.Note(kFP_COPLANAR, 0.0);
    return {};
  }
  if (sec.size() < 3)
  {
    return (sec.size() == 2) ? std::vector<Piece>{{sec[0], sec[1]}} : std::vector<Piece>{};
  }
  const auto in_z = [&](std::size_t j)
  { return std::binary_search(z.begin(), z.end(), j); };
  const std::size_t s0 = *std::find_if(z.begin(), z.end(), [&](std::size_t j)
                                       { return !in_z((j + n - 1) % n); });
  std::vector<std::size_t> run(z.size());
  for (std::size_t i = 0; i < z.size(); i++)
  {
    run[i] = (s0 + i) % n;
  }
  std::vector<std::size_t> srt = run;
  std::sort(srt.begin(), srt.end());
  if (z.size() != sec.size() || srt != z)
  {
    FormStop("FP-POLY", "the points on the plane are not one run of polygon nodes");
  }
  const auto at = [&](std::size_t j)
  { return sec[std::lower_bound(z.begin(), z.end(), j) - z.begin()]; };
  std::vector<Piece> out;
  for (std::size_t i = 0; i + 1 < run.size(); i++)
  {
    out.push_back({at(run[i]), at(run[i + 1])});
  }
  return out;
}

// foldpin._cut_sub (S2d): a polygon's cut as CutPin's, per polygon node and polygon side;
// on += the polygon indices of the nodes on the plane.
std::vector<Piece> CutSub(CutPlane &c, const std::vector<Point3> &P,
                          const std::vector<std::int64_t> &ids,
                          std::vector<std::size_t> &on)
{
  const std::size_t n = P.size();
  std::vector<double> h(n), eh(n);
  std::vector<std::size_t> z;
  for (std::size_t j = 0; j < n; j++)
  {
    const Point3 w = Sub(P[j], c.M);
    const double hj = Dot(w, c.d), ej = c.g.gL + Norm(w) * c.gd;
    h[j] = c.g.Near(kFP_SIDE, hj, 0.0, ej) ? 0.0 : hj;
    eh[j] = ej;
  }
  for (std::size_t j = 0; j < n; j++)
  {
    if (h[j] == 0.0)
    {
      z.push_back(j);
    }
  }
  on.insert(on.end(), z.begin(), z.end());
  return Pieces(c, CutPoints(c, P, ids, h, eh), z, n);
}

// foldpin._keep (S4, FP-NEAR): each piece's ends in NodeLess order (A, B); s = clamp(((M -
// A) . (B - A)) / max((B - A) . (B - A), 1e-300), 0, 1); a piece farther than D from M
// beyond the guard gL + max(e_A, e_B) is dropped. Returns how many were kept.
std::size_t Keep(CutPlane &c, const std::vector<Piece> &pieces, std::vector<Segment> &segs)
{
  std::size_t kept = 0;
  for (const Piece &p : pieces)
  {
    const bool swap = NodeLess(p[1], p[0]);
    const SNode &A = swap ? p[1] : p[0], &B = swap ? p[0] : p[1];
    const Point3 dd = Sub(B.x, A.x);
    const double t =
        PyMin(PyMax(Dot(Sub(c.M, A.x), dd) / PyMax(Dot(dd, dd), 1e-300), 0.0), 1.0);
    const Point3 foot = {A.x[0] + t * dd[0], A.x[1] + t * dd[1], A.x[2] + t * dd[2]};
    const double dist = Norm(Sub(foot, c.M));
    const bool inside = c.g.Near(kFP_NEAR, dist, c.D, c.g.gL + PyMax(A.e, B.e));
    if (dist > c.D && !inside)
    {
      continue;
    }
    segs.push_back({A, B});
    kept++;
  }
  return kept;
}

// foldpin._dedup (S2c (2)-(3), FP-DUP): segments with the same unordered pair of end
// origins are copies of one piece: the first is kept; a copy not of the same bits (its ends
// as an unordered pair of bit patterns, its errors as a set) is the stop FP-DUP-BITS.
bool SameBits(const Point3 &p, const Point3 &q)
{
  return std::memcmp(p.data(), q.data(), sizeof(Point3)) == 0;
}
std::vector<Segment> Dedup(FoldGuard &g, const std::vector<Segment> &segs)
{
  std::map<std::pair<Origin, Origin>, std::size_t> first;
  std::vector<Segment> out;
  for (const Segment &s : segs)
  {
    const auto [lo, hi] = std::minmax(s.A.o, s.B.o);
    const auto [it, fresh] = first.try_emplace({lo, hi}, out.size());
    if (fresh)
    {
      out.push_back(s);
      continue;
    }
    g.Note(kFP_DUP, 0.0);
    const Segment &f = out[it->second];
    const bool ends = (SameBits(s.A.x, f.A.x) && SameBits(s.B.x, f.B.x)) ||
                      (SameBits(s.A.x, f.B.x) && SameBits(s.B.x, f.A.x));
    const bool errs =
        (s.A.e == f.A.e && s.B.e == f.B.e) || (s.A.e == f.B.e && s.B.e == f.A.e);
    if (!ends || !errs)
    {
      FormStop("FP-DUP-BITS", "two copies of one piece are not the same bits");
    }
  }
  return out;
}

// One edge's section geometry (S1): M, d, |b - a| and g_d, and the flood's kept segments.
struct Flood
{
  Point3 M{}, d{};
  double ln = 0.0, gd = 0.0;
  std::vector<Segment> segs;
};

// S1 for the sub-edge sub of the surface: its ends in lexicographic order (A0, B0), M = (A0
// + B0) / 2, d = (B0 - A0) / |B0 - A0|, g_d = max(gA, gL / |B0 - A0|) (G3).
Flood EdgePlane(const FoldGuard &g, const Surface &s, std::size_t sub)
{
  const Point3 &Pa = (*s.node)[(*s.sub)[sub][0]], &Pb = (*s.node)[(*s.sub)[sub][1]];
  const bool swap =
      std::lexicographical_compare(Pb.begin(), Pb.end(), Pa.begin(), Pa.end());
  const Point3 &A0 = swap ? Pb : Pa, &B0 = swap ? Pa : Pb;
  Flood f;
  f.M = {(A0[0] + B0[0]) / 2, (A0[1] + B0[1]) / 2, (A0[2] + B0[2]) / 2};
  const Point3 v = Sub(B0, A0);
  f.ln = Norm(v);
  f.d = {v[0] / f.ln, v[1] / f.ln, v[2] / f.ln};
  f.gd = PyMax(g.gA, g.gL / f.ln);
  return f;
}

// foldpin._flood_sub (S2, S2b, S2d; version 2.1): the flood from the surface triangles
// holding the edge's sub-edge, LIFO (the record's order; the kept set reads none); each
// triangle cut as the polygon of its subdivided sides; a kept one pushes the fan of every
// polygon node read on the plane (FP-FAN) and its unseen neighbours through its sub-edges;
// then Dedup.
Flood FloodSub(FoldGuard &g, Surface &s, std::size_t sub, double D)
{
  Flood f = EdgePlane(g, s, sub);
  CutPlane c{g, f.M, f.d, f.gd, D};
  const std::uint32_t gen = ++s.generation;
  std::vector<std::size_t> todo, on;
  const auto push = [&](std::size_t u)
  {
    const bool fresh = s.stamp[u] != gen;
    s.stamp[u] = gen;
    if (fresh)
    {
      todo.push_back(u);
    }
    return fresh;
  };
  for (const std::size_t t : s.sub_tri.Row(sub))
  {
    push(t);
  }
  std::vector<Segment> segs;
  std::vector<Point3> P;
  while (!todo.empty())
  {
    const std::size_t t = todo.back();
    todo.pop_back();
    const std::vector<std::int64_t> ids = PolygonOf(s, t);
    on.clear();
    P.clear();
    for (const auto i : ids)
    {
      P.push_back((*s.node)[i]);
    }
    std::vector<Piece> pieces;
    if (ids.size() == 3)
    {
      const std::vector<SNode> sec = CutPin(c, P, ids, on);
      if (sec.size() >= 2)
      {
        pieces.push_back({sec[0], sec[1]});
      }
    }
    else
    {
      pieces = CutSub(c, P, ids, on);
    }
    if (Keep(c, pieces, segs) == 0)
    {
      continue;
    }
    for (const std::size_t j : on)
    {
      for (const std::size_t u : s.fan.Row(static_cast<std::size_t>(ids[j])))
      {
        if (push(u))
        {
          g.Note(kFP_FAN, 0.0);
        }
      }
    }
    for (const std::size_t e : s.tri_sub.Row(t))
    {
      for (const std::size_t u : s.sub_tri.Row(e))
      {
        push(u);
      }
    }
  }
  f.segs = Dedup(g, segs);
  return f;
}

// THE ONE PREDICATE END AT cur (FOLD-PIN S6, P2-R24): the end P of a segment is at the
// walk's node cur when |P - cur| lies within max(gL, e(P) + e(cur)) of 0 (FP-JOIN):
// recorded at a candidate's two sites, unrecorded where ends at cur are counted
// (foldpin._has_end and FP-BRANCH's count test dist - guard <= 0: the same truth in
// binary64). The origins ride with the nodes for a later form (the join by origin:
// measured, not adopted, FP-R14).
bool EndAt(FoldGuard &g, const SNode &P, const SNode &cur, const SiteInfo *site)
{
  const double dist = Norm(Sub(P.x, cur.x)), guard = PyMax(g.gL, P.e + cur.e);
  return site ? g.Near(*site, dist, 0.0, guard) : std::abs(dist - 0.0) / guard <= 1.0;
}
bool HasEnd(FoldGuard &g, const Segment &s, const SNode &cur)
{
  return EndAt(g, s.A, cur, nullptr) || EndAt(g, s.B, cur, nullptr);
}

// A walk candidate: the segment and its far end (as cut, before any clip).
struct Cand
{
  std::size_t j;
  SNode far;
};

// foldpin._cands: the unused segments with an end at cur, end A tested before B.
std::vector<Cand> Cands(FoldGuard &g, const std::vector<Segment> &segs,
                        const std::vector<char> &used, const SNode &cur)
{
  std::vector<Cand> out;
  for (std::size_t j = 0; j < segs.size(); j++)
  {
    if (used[j])
    {
      continue;
    }
    if (EndAt(g, segs[j].A, cur, &kFP_JOIN))
    {
      out.push_back({j, segs[j].B});
    }
    else if (EndAt(g, segs[j].B, cur, &kFP_JOIN))
    {
      out.push_back({j, segs[j].A});
    }
  }
  return out;
}

// foldpin._ends_used: the used segments with an end at cur.
std::size_t EndsUsed(FoldGuard &g, const std::vector<Segment> &segs,
                     const std::vector<char> &used, const SNode &cur)
{
  std::size_t n = 0;
  for (std::size_t j = 0; j < segs.size(); j++)
  {
    n += (used[j] && HasEnd(g, segs[j], cur)) ? 1 : 0;
  }
  return n;
}

// A walk (S6): its nodes from M, the used segments and their count, its tie points.
struct Walk
{
  std::vector<SNode> out;
  std::vector<char> used;
  std::size_t n_used = 0;
  int ties = 0;
};

// foldpin._straightest (S6b, FP-TURN): the turn a_i = atan2(|u x w_i|, u . w_i) of each
// candidate from the incoming u = cur - prev (w_i = Q_i - cur; the C library's atan2), its
// guard g_i = gA + (e(cur) + e(prev)) / |u| + (e(Q_i) + e(cur)) / |w_i|; the tied set: the
// candidates at the smallest turn a* or within g_i + g* of it (g* the largest guard at a*).
std::vector<Cand> Straightest(FoldGuard &g, const std::vector<Cand> &cands,
                              const SNode &cur, const SNode &prev)
{
  const Point3 u = Sub(cur.x, prev.x);
  const double lu = PyMax(Norm(u), 1e-300);
  std::vector<double> a, gi;
  for (const Cand &c : cands)
  {
    const Point3 w = Sub(c.far.x, cur.x);
    a.push_back(std::atan2(Norm(Cross(u, w)), Dot(u, w)));
    gi.push_back(g.gA + (cur.e + prev.e) / lu + (c.far.e + cur.e) / PyMax(Norm(w), 1e-300));
  }
  double ab = a[0], gb = -std::numeric_limits<double>::infinity();
  for (const double ai : a)
  {
    ab = PyMin(ab, ai);
  }
  for (std::size_t i = 0; i < a.size(); i++)
  {
    gb = (a[i] == ab) ? PyMax(gb, gi[i]) : gb;
  }
  std::vector<Cand> pick;
  for (std::size_t i = 0; i < a.size(); i++)
  {
    if (a[i] == ab || g.Near(kFP_TURN, a[i], ab, gi[i] + gb))
    {
      pick.push_back(cands[i]);
    }
  }
  return pick;
}

// S7's clip: the point at D from M on the segment from cur to Q (the root of |cur + s v -
// M| = D, v = Q - cur), its error G5: e_m + (e_m + gL) / cos(w) with the floors of Q-5.
SNode Clip(const FoldGuard &g, const Point3 &M, double D, const SNode &cur, const SNode &Q)
{
  const Point3 v = Sub(Q.x, cur.x), w0 = Sub(cur.x, M);
  const double qa = Dot(v, v), qb = 2.0 * Dot(w0, v), qc = Dot(w0, w0) - D * D;
  const double disc = PyMax(qb * qb - 4.0 * qa * qc, 0.0);
  const double t = (qa > 0) ? (-qb + std::sqrt(disc)) / (2.0 * qa) : 0.0;
  SNode x;
  x.x = {cur.x[0] + t * v[0], cur.x[1] + t * v[1], cur.x[2] + t * v[2]};
  const double ca = std::abs(Dot(Sub(x.x, M), v)) / PyMax(D * Norm(v), 1e-300);
  const double em = PyMax(cur.e, Q.e);
  x.e = em + (em + g.gL) / PyMax(ca, 1e-300);
  return x;
}

// foldpin._step (S6c): the candidate taken (used); FP-BRANCH counts the other unused
// segments with an end at cur (less one at the first walk's first step at M); FP-CLIP: |Q -
// M| >= D (inclusive within gL + e(Q)) ends the walk at the clip (S7); else Q is appended.
// True when the walk ends there.
bool Step(FoldGuard &g, const std::vector<Segment> &segs, const Point3 &M, double D,
          Walk &w, const Cand &cand)
{
  const SNode cur = w.out.back();
  w.used[cand.j] = 1;
  w.n_used++;
  int more = 0;
  for (std::size_t j = 0; j < segs.size(); j++)
  {
    more += (!w.used[j] && HasEnd(g, segs[j], cur)) ? 1 : 0;
  }
  g.branch += std::max(0, more - ((w.out.size() == 1 && w.n_used == 1) ? 1 : 0));
  const SNode &Q = cand.far;
  const double dQ = Norm(Sub(Q.x, M));
  const bool inside = g.Near(kFP_CLIP, dQ, D, g.gL + Q.e);
  w.out.push_back((dQ >= D || inside) ? Clip(g, M, D, cur, Q) : Q);
  return dQ >= D || inside;
}

// THE BOUND (FOLD-PIN S6d, FP-R6 (3)): more than 4 tied points on a section or more than 16
// sections in all: no section is read, the edge reads FOLD-TURN with tie_bound.
struct TieBound
{
};
constexpr int kTiePoints = 4;
constexpr std::size_t kTieSections = 16;
struct WalkState
{
  bool halves = false, branched = false;
};

// foldpin._walk_one (S6a-S6c): every completion of one walk from w.out.back(), appended to
// acc. A branching point (more than two segment ends at cur, used or not): the straightest
// continuation; two or more left, or no incoming segment, and the walk forks on each (ties
// + 1). Elsewhere the one candidate, or, at M with two ends, the half 'first' (S6a).
void WalkOne(FoldGuard &g, const std::vector<Segment> &segs, const Point3 &M, double D,
             Walk w, std::size_t first, WalkState &st, std::vector<Walk> &acc)
{
  while (true)
  {
    const SNode cur = w.out.back();
    const std::vector<Cand> cands = Cands(g, segs, w.used, cur);
    if (cands.empty())
    {
      break;
    }
    std::vector<Cand> pick{cands[0]};
    if (cands.size() + EndsUsed(g, segs, w.used, cur) > 2)
    {
      st.branched = true;
      pick =
          (w.out.size() > 1) ? Straightest(g, cands, cur, w.out[w.out.size() - 2]) : cands;
    }
    else if (cands.size() == 2)
    {
      pick = {cands[first]};
      st.halves = true;
    }
    if (pick.size() > 1)
    {
      if (w.ties + 1 > kTiePoints)
      {
        throw TieBound{};
      }
      for (const Cand &c : pick)
      {
        Walk w2 = w;
        w2.ties++;
        if (Step(g, segs, M, D, w2, c))
        {
          acc.push_back(std::move(w2));
        }
        else
        {
          WalkOne(g, segs, M, D, std::move(w2), first, st, acc);
        }
      }
      return;
    }
    if (Step(g, segs, M, D, w, pick[0]))
    {
      break;
    }
  }
  acc.push_back(std::move(w));
}

// A section of the walks (S6d): the first walk b1 and the second b2 (each from M), its
// ties.
struct SectionWalks
{
  std::vector<SNode> b1, b2;
  int ties = 0;
};

// foldpin._sections_from: every completion of the first walk from M, each followed by every
// completion of the second (from M, with the first's used set); past 16 sections: the
// bound.
std::vector<SectionWalks> SectionsFrom(FoldGuard &g, const std::vector<Segment> &segs,
                                       const SNode &M, double D, std::size_t first,
                                       WalkState &st)
{
  std::vector<Walk> w1;
  WalkOne(g, segs, M.x, D, Walk{{M}, std::vector<char>(segs.size(), 0), 0, 0}, first, st,
          w1);
  std::vector<SectionWalks> secs;
  for (const Walk &c1 : w1)
  {
    std::vector<Walk> w2;
    WalkOne(g, segs, M.x, D, Walk{{M}, c1.used, c1.n_used, c1.ties}, first, st, w2);
    for (const Walk &c2 : w2)
    {
      secs.push_back({c1.out, c2.out, c2.ties});
    }
    if (secs.size() > kTieSections)
    {
      throw TieBound{};
    }
  }
  return secs;
}

// foldpin._vset: the sections' node sequences V = b2 reversed + b1 without M (each reversed
// when asked), as a set (sorted, equal ones once; compared by value as Python's tuples).
std::vector<std::vector<Point3>> NodeSet(const std::vector<SectionWalks> &secs,
                                         bool reversed)
{
  std::vector<std::vector<Point3>> out;
  for (const SectionWalks &s : secs)
  {
    std::vector<Point3> V;
    for (auto it = s.b2.rbegin(); it != s.b2.rend(); ++it)
    {
      V.push_back(it->x);
    }
    for (std::size_t k = 1; k < s.b1.size(); k++)
    {
      V.push_back(s.b1[k].x);
    }
    if (reversed)
    {
      std::reverse(V.begin(), V.end());
    }
    out.push_back(std::move(V));
  }
  std::sort(out.begin(), out.end());
  out.erase(std::unique(out.begin(), out.end()), out.end());
  return out;
}

// foldpin._sections (S6a, S6d; FP-R9): the sections of the first order of M's two halves;
// when that order met a branching point, the other order too: if the set of its sections,
// each reversed, is not the first's, every section of both orders, each with one more tie
// point (past the bound: TieBound).
std::vector<SectionWalks> Sections(FoldGuard &g, const std::vector<Segment> &segs,
                                   const SNode &M, double D)
{
  WalkState st;
  std::vector<SectionWalks> secs = SectionsFrom(g, segs, M, D, 0, st);
  if (st.halves && st.branched)
  {
    std::vector<SectionWalks> alt = SectionsFrom(g, segs, M, D, 1, st);
    if (NodeSet(secs, false) != NodeSet(alt, true))
    {
      secs.insert(secs.end(), alt.begin(), alt.end());
      int most = 0;
      for (SectionWalks &s : secs)
      {
        most = std::max(most, ++s.ties);
      }
      if (secs.size() > kTieSections || most > kTiePoints)
      {
        throw TieBound{};
      }
    }
  }
  return secs;
}

// foldpin._frame (D1-D3): FP-DIR, d's lexicographic sign with the guard g_d (d := -d when
// negative); FP-AXIS, a = the first axis within g_d of the smallest |d_k|; e1 = d x a / |d
// x a|, e2 = d x e1.
std::array<Point3, 2> SectionFrame(FoldGuard &g, Point3 d, double gd)
{
  if (g.LexSign(kFP_DIR, d, gd) < 0)
  {
    d = {-d[0], -d[1], -d[2]};
  }
  const int ax = g.Axis(kFP_AXIS, d, gd);
  Point3 a{0.0, 0.0, 0.0};
  a[ax] = 1.0;
  const Point3 c = Cross(d, a);
  const double n1 = Norm(c);
  const Point3 e1 = {c[0] / n1, c[1] / n1, c[2] / n1};
  return {e1, Cross(d, e1)};
}

// foldpin._sense_reversed (D4, FP-SENSE): the lexicographic sign of V[n - 1] - V[0] with
// the guard max(gL, e_0 + e_{n-1}); every component within it: the next pair inwards
// decides; every pair within: the section is its own reverse (FP-SENSE-PAL), read as built.
bool SenseReversed(FoldGuard &g, const std::vector<Point3> &V, const std::vector<double> &E)
{
  const std::size_t n = V.size();
  for (std::size_t k = 0; k < n / 2; k++)
  {
    const int s =
        g.LexSign(kFP_SENSE, Sub(V[n - 1 - k], V[k]), PyMax(g.gL, E[k] + E[n - 1 - k]));
    if (s != 0)
    {
      return s < 0;
    }
  }
  g.Note(kFP_SENSE_PAL, 0.0);
  return false;
}

// A reading's code: -2 none (FOLD-SHORT: no section read), -1 a null reading (SMOOTH), else
// the statement's code at M (0 SECTION, 1 TURN, 2 WINDOW).
constexpr int kNoCode = -2;
FoldKind KindOf(int code)
{
  return (code == kNoCode) ? FoldKind::kFoldShort
         : (code == 0 || code == -1)
             ? FoldKind::kSmooth
             : ((code == 1) ? FoldKind::kFoldTurn : FoldKind::kFoldWindow);
}
// R4's precedence FOLD-TURN, FOLD-WINDOW, FOLD-SHORT, SMOOTH.
int Rank(FoldKind k)
{
  return (k == FoldKind::kFoldTurn)     ? 0
         : (k == FoldKind::kFoldWindow) ? 1
         : (k == FoldKind::kFoldShort)  ? 2
                                        : 3;
}

// R2 (foldpin.statement_code, '19h'): the class statement (StageA, StageB) on the section
// P2 (rows x, y, statement um) as ONE OPEN chain with no others and metal_left, its guard's
// X = Xs; a null reading: -1; else the code read at q = the arclength of node im (left to
// right,
// |.| = sqrt(dx dx + dy dy)).
int StatementCode(const std::vector<double> &P2, std::size_t im, double Xs)
{
  const Guard guard(Xs);
  const StatementChain chain{P2, false, true};
  const ChainReading res = StageB(guard, StageA(guard, chain), {}, chain.metal_left);
  if (res.atoms.null)
  {
    return -1;
  }
  double q = 0.0;
  for (std::size_t i = 0; i < im; i++)
  {
    const double dx = P2[2 * i + 2] - P2[2 * i], dy = P2[2 * i + 3] - P2[2 * i + 1];
    q += std::sqrt(dx * dx + dy * dy);
  }
  const std::array<double, 1> at{q};
  return Read(guard, res, at).code[0];
}

// One section's reading (foldpin._read_section): kind, code, sizes, the turn at M (deg; NaN
// when M is an end), the kept section's length (statement um) and the four orientations'
// codes (as read, x mirrored, reversed, both).
struct SectionRead
{
  FoldKind kind = FoldKind::kFoldShort;
  int code = kNoCode, nV = 0, nkept = 0;
  double turn = std::numeric_limits<double>::quiet_NaN(), length = 0.0;
  std::array<int, 4> orient{kNoCode, kNoCode, kNoCode, kNoCode};
};

// The section's rows in statement units (R1): ((V_i - V_im) . e1 s, (V_i - V_im) . e2 s).
std::vector<double> StatementRows(const std::vector<Point3> &V, std::size_t im,
                                  const std::array<Point3, 2> &e, double sc)
{
  std::vector<double> P2;
  for (const Point3 &x : V)
  {
    P2.push_back(Dot(Sub(x, V[im]), e[0]) * sc);
    P2.push_back(Dot(Sub(x, V[im]), e[1]) * sc);
  }
  return P2;
}

// S8 and F1: V = b2 reversed + b1 without M (M at im), each node with its error; fewer than
// 3 nodes: none read; else the exact filter of the open chain at X and R with M fixed.
bool SectionNodes(const SectionWalks &s, double X, double R, std::vector<Point3> &V,
                  std::vector<double> &E, std::size_t &im, SectionRead &r)
{
  for (auto it = s.b2.rbegin(); it != s.b2.rend(); ++it)
  {
    V.push_back(it->x);
    E.push_back(it->e);
  }
  for (std::size_t k = 1; k < s.b1.size(); k++)
  {
    V.push_back(s.b1[k].x);
    E.push_back(s.b1[k].e);
  }
  im = s.b2.size() - 1;
  r.nV = static_cast<int>(V.size());
  if (V.size() < 3)
  {
    return false;
  }
  std::vector<double> P;
  for (const Point3 &x : V)
  {
    P.insert(P.end(), x.begin(), x.end());
  }
  std::vector<std::uint8_t> fixed(V.size(), 0);
  fixed[im] = 1;
  const std::vector<std::size_t> kept = KeptNodes(P, false, X, R, fixed);
  std::vector<Point3> Vk;
  std::vector<double> Ek;
  for (const std::size_t i : kept)
  {
    im = (i == s.b2.size() - 1) ? Vk.size() : im;
    Vk.push_back(V[i]);
    Ek.push_back(E[i]);
  }
  V.swap(Vk);
  E.swap(Ek);
  r.nkept = static_cast<int>(V.size());
  return true;
}

// One section read (foldpin._read_section; S8, F1, D1-D4, R1-R3).
SectionRead ReadSection(FoldGuard &g, const SectionWalks &s, const Point3 &d, double gd,
                        double X, double R)
{
  SectionRead r;
  std::vector<Point3> V;
  std::vector<double> E;
  std::size_t im = 0;
  if (!SectionNodes(s, X, R, V, E, im, r))
  {
    return r;
  }
  const std::array<Point3, 2> e = SectionFrame(g, d, gd);
  const std::size_t n = V.size();
  if (SenseReversed(g, V, E))
  {
    std::reverse(V.begin(), V.end());
    std::reverse(E.begin(), E.end());
    im = n - 1 - im;
  }
  const double sc = kRStatementUm / R;
  const std::vector<double> P2 = StatementRows(V, im, e, sc);
  if (0 < im && im < n - 1)
  {
    const double u0 = P2[2 * im] - P2[2 * im - 2], u1 = P2[2 * im + 1] - P2[2 * im - 1],
                 w0 = P2[2 * im + 2] - P2[2 * im], w1 = P2[2 * im + 3] - P2[2 * im + 1];
    r.turn = Degrees(std::atan2(u0 * w1 - u1 * w0, u0 * w0 + u1 * w1));
  }
  for (std::size_t i = 0; i + 1 < n; i++)
  {
    const double dx = P2[2 * i + 2] - P2[2 * i], dy = P2[2 * i + 3] - P2[2 * i + 1];
    r.length += std::sqrt(dx * dx + dy * dy);
  }
  const double Xs = X * sc;
  r.code = StatementCode(P2, im, Xs);
  r.kind = KindOf(r.code);
  std::vector<double> mirror = P2, back(P2.size()), both;
  for (std::size_t i = 0; i < n; i++)
  {
    mirror[2 * i] = P2[2 * i] * -1.0;
    back[2 * i] = P2[2 * (n - 1 - i)];
    back[2 * i + 1] = P2[2 * (n - 1 - i) + 1];
  }
  both = back;
  for (std::size_t i = 0; i < n; i++)
  {
    both[2 * i] = back[2 * i] * -1.0;
  }
  r.orient = {r.code, StatementCode(mirror, im, Xs), StatementCode(back, n - 1 - im, Xs),
              StatementCode(both, n - 1 - im, Xs)};
  return r;
}

// R4 on several sections (foldpin._read_sections): the kind the first in the precedence
// among theirs; nV, nkept and the length the largest over the winning sections; the turn
// theirs of largest |turn| (then the larger); the code 1 / 2 for a fold kind, none for
// FOLD-SHORT, for SMOOTH 0 if any winning section reads 0 else -1; per orientation the
// precedence over all (by kind, then a code 0 first).
void Precedence(const std::vector<SectionRead> &reads, FoldReading &out)
{
  int best = 3;
  for (const SectionRead &r : reads)
  {
    best = std::min(best, Rank(r.kind));
  }
  bool any0 = false, first = true;
  double turn = std::numeric_limits<double>::quiet_NaN();
  for (const SectionRead &r : reads)
  {
    if (Rank(r.kind) != best)
    {
      continue;
    }
    out.kind = r.kind;
    out.code_at_M = static_cast<std::int8_t>(first ? r.code : out.code_at_M);
    first = false;
    any0 |= (r.code == 0);
    out.nV = std::max(out.nV, r.nV);
    out.nkept = std::max(out.nkept, r.nkept);
    out.kept_length = std::max(out.kept_length, r.length);
    const auto key = [](double t) { return std::make_pair(std::abs(t), t); };
    turn = (!std::isnan(r.turn) && (std::isnan(turn) || key(r.turn) > key(turn))) ? r.turn
                                                                                  : turn;
  }
  out.code_at_M = (out.kind == FoldKind::kSmooth) ? (any0 ? 0 : -1) : out.code_at_M;
  out.turn_deg = turn;
  for (std::size_t k = 0; k < 4; k++)
  {
    const auto key = [&](int c) { return std::make_pair(Rank(KindOf(c)), c != 0); };
    int c = reads[0].orient[k];
    for (const SectionRead &r : reads)
    {
      c = (key(r.orient[k]) < key(c)) ? r.orient[k] : c;
    }
    out.orient[k] = static_cast<std::int8_t>(c);
  }
}

// The walks' sections read (foldpin._read_sections), M's origin the edge's side.
void ReadSections(FoldGuard &g, const Flood &f, const std::array<std::int64_t, 2> &side,
                  double X, double R, FoldReading &out)
{
  // D_section = R + r_o, r_o = sqrt 2 R, in the reference's own arithmetic
  // (params.py:89-90: r_o = math.sqrt(2.0) * R, D = R + r_o): sqrt(2.0) inline, as the
  // pinned page reads it.
  const double D = R + std::sqrt(2.0) * R;
  const SNode M{f.M, g.gL, {'s', std::min(side[0], side[1]), std::max(side[0], side[1])}};
  std::vector<SectionWalks> secs;
  try
  {
    secs = Sections(g, f.segs, M, D);
  }
  catch (const TieBound &)
  {
    out.kind = FoldKind::kFoldTurn;
    out.code_at_M = 1;
    out.tie_bound = true;
    out.walks = 0;
    return;
  }
  std::vector<SectionRead> reads;
  for (const SectionWalks &sw : secs)
  {
    reads.push_back(ReadSection(g, sw, f.d, f.gd, X, R));
  }
  if (reads.size() == 1)
  {
    const SectionRead &r = reads[0];
    out.kind = r.kind;
    out.code_at_M = static_cast<std::int8_t>(r.code);
    out.nV = r.nV;
    out.nkept = r.nkept;
    out.turn_deg = r.turn;
    out.kept_length = r.length;
    for (std::size_t k = 0; k < 4; k++)
    {
      out.orient[k] = static_cast<std::int8_t>(r.orient[k]);
    }
    return;
  }
  out.branch_tie = true;
  out.walks = static_cast<int>(reads.size());
  Precedence(reads, out);
}

// ONE EDGE's FOLD READING (foldpin.edge_reading under PIN21): the flood (S1-S5), fewer than
// 2 segments FOLD-SHORT with the defaults; the walks' sections (S6; past the bound
// FOLD-TURN, code 1, tie_bound, walks 0); one section: its reading; several: R4's
// precedence, branch_tie, walks = the sections. In two steps: the flood, which walks the
// surface (FloodSub), then ReadFlood, which reads the flood, the edge's two nodes and the
// guard alone.
FoldReading ReadFlood(FoldGuard &g, const Flood &f, const std::array<std::int64_t, 2> &side,
                      double X, double R)
{
  FoldReading out;
  out.kind = FoldKind::kFoldShort;
  out.code_at_M = kNoCode;
  out.orient = {kNoCode, kNoCode, kNoCode, kNoCode};
  out.turn_deg = std::numeric_limits<double>::quiet_NaN();
  out.nseg = static_cast<int>(f.segs.size());
  if (f.segs.size() >= 2)
  {
    ReadSections(g, f, side, X, R, out);
  }
  out.answer = (out.kind == FoldKind::kSmooth) ? FoldAnswer::kSmooth : FoldAnswer::kFold;
  out.branch = g.branch;
  out.margins = g.Margins();
  return out;
}

FoldReading ReadEdge(Surface &s, std::size_t sub, double X, double R)
{
  FoldGuard g(X, R);
  // D_section as in ReadSections (sqrt(2.0) inline, as the pinned page reads it).
  const double D = R + std::sqrt(2.0) * R;
  const Flood f = FloodSub(g, s, sub, D);
  return ReadFlood(g, f, (*s.sub)[sub], X, R);
}

// The words a stop of an edge's reading gains: the edge by its two end nodes (S2c (3)).
std::string EdgeNamed(const char *what, const std::array<std::int64_t, 2> &e)
{
  return std::string(what) + " (the edge of the welded nodes " + std::to_string(e[0]) +
         " and " + std::to_string(e[1]) + ")";
}

// An edge's reading; a named stop of the form names the edge by its two end nodes (S2c
// (3)).
FoldReading ReadEdgeNamed(Surface &s, std::size_t sub, double X, double R)
{
  try
  {
    return ReadEdge(s, sub, X, R);
  }
  catch (const FoldFormStop &err)  // the named stop keeps its kind (the seam's catch)
  {
    throw FoldFormStop(EdgeNamed(err.what(), (*s.sub)[sub]));
  }
  catch (const std::logic_error &err)
  {
    throw std::logic_error(EdgeNamed(err.what(), (*s.sub)[sub]));
  }
}

// THE READINGS OVER THE RANKS (identificationv2spread.hpp, kind kFoldSections). An item:
// X, R, the guard's state after the edge's flood, the edge's two nodes and the flood; its
// result: 0 and the reading, or 1 | 2 and the words of a stop of the form | of a logic
// error (the root names the edge). Each Put names EVERY member of its type by a
// structured binding: a member added to the type breaks the build here.
void PutMargins(SpreadWriter &w, const std::vector<FoldMargin> &margins)
{
  w.Put<std::uint64_t>(margins.size());
  for (const FoldMargin &m : margins)
  {
    const auto &[site, inside_max, outside_min, inside] = m;
    w.PutBytes(site), w.Put(inside_max), w.Put(outside_min);
    w.Put<std::int64_t>(inside);
  }
}

std::vector<FoldMargin> GetMargins(SpreadReader &in)
{
  const auto n = in.Get<std::uint64_t>();
  in.Need(n);  // a margin holds at least a byte
  std::vector<FoldMargin> margins(n);
  for (FoldMargin &m : margins)
  {
    m.site = std::string(in.Bytes());
    m.inside_max = in.Get<double>(), m.outside_min = in.Get<double>();
    m.inside = static_cast<long>(in.Get<std::int64_t>());
  }
  return margins;
}

void PutNode(SpreadWriter &w, const SNode &n)
{
  const auto &[x, e, o] = n;
  const auto &[kind, a, b] = o;
  w.Put(x), w.Put(e), w.Put(kind), w.Put(a), w.Put(b);
}

SNode GetNode(SpreadReader &in)
{
  SNode n;
  n.x = in.Get<Point3>(), n.e = in.Get<double>();
  n.o.kind = in.Get<char>(), n.o.a = in.Get<std::int64_t>();
  n.o.b = in.Get<std::int64_t>();
  return n;
}

void PutFlood(SpreadWriter &w, const Flood &f)
{
  const auto &[M, d, ln, gd, segs] = f;
  w.Put(M), w.Put(d), w.Put(ln), w.Put(gd);
  w.Put<std::uint64_t>(segs.size());
  for (const Segment &s : segs)
  {
    const auto &[A, B] = s;
    PutNode(w, A), PutNode(w, B);
  }
}

Flood GetFlood(SpreadReader &in)
{
  Flood f;
  f.M = in.Get<Point3>(), f.d = in.Get<Point3>();
  f.ln = in.Get<double>(), f.gd = in.Get<double>();
  const auto n = in.Get<std::uint64_t>();
  in.Need(n);  // a segment holds at least a byte
  f.segs.resize(n);
  for (Segment &s : f.segs)
  {
    s.A = GetNode(in), s.B = GetNode(in);
  }
  return f;
}

void PutReading(SpreadWriter &w, const FoldReading &r)
{
  const auto &[edge, diel, ends, answer, kind, after, code_at_M, orient, nseg, nV, nkept,
               branch, turn_deg, kept_length, branch_tie, walks, tie_bound, margins] = r;
  w.Put(edge), w.Put(diel), w.Put(ends), w.Put(answer), w.Put(kind), w.Put(after);
  w.Put(code_at_M), w.Put(orient), w.Put(nseg), w.Put(nV), w.Put(nkept), w.Put(branch);
  w.Put(turn_deg), w.Put(kept_length), w.Put(branch_tie), w.Put(walks), w.Put(tie_bound);
  PutMargins(w, margins);
}

FoldReading GetReading(SpreadReader &in)
{
  FoldReading r;
  r.edge = in.Get<std::int64_t>(), r.diel = in.Get<bool>();
  r.ends = in.Get<std::array<std::int64_t, 2>>();
  r.answer = in.Get<FoldAnswer>(), r.kind = in.Get<FoldKind>();
  r.after = in.Get<FoldAfter>();
  r.code_at_M = in.Get<std::int8_t>(), r.orient = in.Get<std::array<std::int8_t, 4>>();
  r.nseg = in.Get<int>(), r.nV = in.Get<int>(), r.nkept = in.Get<int>();
  r.branch = in.Get<int>();
  r.turn_deg = in.Get<double>(), r.kept_length = in.Get<double>();
  r.branch_tie = in.Get<bool>(), r.walks = in.Get<int>(), r.tie_bound = in.Get<bool>();
  r.margins = GetMargins(in);
  return r;
}

// ReadEdgeNamed of the sub-edges sub_of(0 .. n - 1), each handed to done(k, reading) in
// order. With a spread: in calls of at most kSpreadCallBytes of floods; each edge's flood
// on the root (it walks the surface), the rest of its reading on a rank, from the flood
// and the guard's state after it (where a call did not complete: the same kernel on the
// root, item by item). A stop is raised where the one-by-one loop raises it: after every
// reading before its edge was handed on.
template <class SubOf, class Done>
void ReadEdgesNamed(Surface &s, std::size_t n, SubOf sub_of, Done done, double X, double R,
                    const RootSpread *spread)
{
  if (!spread)
  {
    for (std::size_t k = 0; k < n; k++)
    {
      done(k, ReadEdgeNamed(s, sub_of(k), X, R));
    }
    return;
  }
  const double D = R + std::sqrt(2.0) * R;  // as ReadEdge
  for (std::size_t k0 = 0; k0 < n;)
  {
    std::vector<std::string> items;
    std::vector<std::array<std::int64_t, 2>> side;
    std::size_t bytes = 0;
    std::exception_ptr stop;  // of sub_of or of a flood: the call ends before its edge
    for (std::size_t k = k0; k < n && bytes < kSpreadCallBytes && !stop; k++)
    {
      try
      {
        const std::size_t sub = sub_of(k);
        try
        {
          FoldGuard g(X, R);
          const Flood f = FloodSub(g, s, sub, D);
          SpreadWriter w;
          w.Put(X), w.Put(R), w.Put<std::int32_t>(g.branch);
          PutMargins(w, g.Margins());
          w.Put((*s.sub)[sub]);
          PutFlood(w, f);
          items.push_back(std::move(w.out)), side.push_back((*s.sub)[sub]);
          bytes += items.back().size();
        }
        catch (const FoldFormStop &err)  // as ReadEdgeNamed
        {
          throw FoldFormStop(EdgeNamed(err.what(), (*s.sub)[sub]));
        }
        catch (const std::logic_error &err)
        {
          throw std::logic_error(EdgeNamed(err.what(), (*s.sub)[sub]));
        }
      }
      catch (...)
      {
        stop = std::current_exception();
      }
    }
    const auto take = [&](std::size_t j, const std::string &reply)
    {
      SpreadReader in{reply};
      const auto status = in.Get<std::uint8_t>();
      if (status != 0)
      {
        const std::string what = EdgeNamed(std::string(in.Bytes()).c_str(), side[j]);
        if (status == 1)
        {
          throw FoldFormStop(what);
        }
        throw std::logic_error(what);
      }
      done(k0 + j, GetReading(in));
    };
    std::vector<std::string> replies;
    try
    {
      replies = spread->Run(SpreadKind::kFoldSections, items);
    }
    catch (const SpreadFailure &)
    {
      for (std::size_t j = 0; j < items.size(); j++)
      {
        take(j, FoldSectionsKernel(items[j]));
      }
    }
    for (std::size_t j = 0; j < replies.size(); j++)
    {
      take(j, replies[j]);
    }
    if (stop)
    {
      std::rethrow_exception(stop);
    }
    k0 += items.size();
  }
}

// The edge's two end nodes in the lexicographic order of their positions.
std::array<std::int64_t, 2> LexEnds(const std::vector<Point3> &node,
                                    const std::array<std::int64_t, 2> &e)
{
  const Point3 &a = node[e[0]], &b = node[e[1]];
  const bool swap = std::lexicographical_compare(b.begin(), b.end(), a.begin(), a.end());
  return swap ? std::array<std::int64_t, 2>{e[1], e[0]} : e;
}

// F_box (FOLD-PIN C1; base 12 classify.py:253-257): every metal incidence of the edge is a
// truncation face (its metal is exterior PEC).
bool FBox(const EdgeClassification &c, std::size_t e)
{
  for (auto k = c.edge_tri_offsets[e]; k < c.edge_tri_offsets[e + 1]; k++)
  {
    const std::uint8_t kind = c.triangle_kind[c.edge_tri[k]];
    if ((kind & kKindMetal) && !(kind & kKindTruncation))
    {
      return false;
    }
  }
  return true;
}

// The index of the sub-edge e in the sorted list subs (a stop when absent).
std::size_t SubIndex(const std::vector<std::array<std::int64_t, 2>> &subs,
                     const std::array<std::int64_t, 2> &e)
{
  const auto it = std::lower_bound(subs.begin(), subs.end(), e);
  if (it == subs.end() || *it != e)
  {
    FormStop("I1", "a DIEL-UNDECIDED edge is not a sub-edge of the interface surface");
  }
  return static_cast<std::size_t>(it - subs.begin());
}

// The DIEL-UNDECIDED edges read SMOOTH leave the dielectric list (the order kept).
void DropDielEdges(EdgeClassification &c, const std::vector<char> &drop)
{
  std::size_t k = 0;
  for (std::size_t i = 0; i < c.diel_edge.size(); i++)
  {
    if (!drop[i])
    {
      c.diel_edge[k] = c.diel_edge[i];
      c.diel_class[k] = c.diel_class[i];
      c.diel_m[k++] = c.diel_m[i];
    }
  }
  c.diel_edge.resize(k);
  c.diel_class.resize(k);
  c.diel_m.resize(k);
}

// THE PERIMETER TABLE after the decision (design note 7.5): P1's rows on the reclassified
// edges (the facet edges leave the metal total) and the F and F_box lengths.
void Perimeter(const EdgeClassification &c, FoldPerimeter &p)
{
  const PerimeterLengths l = EdgeLengths(c);
  p = {l.s,     l.p,         l.c,
       0.0,     0.0,         l.w,
       l.gamma, l.metal,     l.unclassified,
       l.diel,  l.undecided, l.diel_undecided};
  for (std::size_t e = 0; e < c.edge.size(); e++)
  {
    const double L = Norm(Sub(c.node[c.edge[e][1]], c.node[c.edge[e][0]]));
    p.f += (c.edge_class[e] == kClassF) ? L : 0.0;
    p.f_box += c.edge_fbox[e] ? L : 0.0;
  }
}

// THE CLASSES AFTER (FOLD-PIN C1-C2; design note 7.5, 7.7): an UNDECIDED edge read SMOOTH
// becomes INTERIOR with edge_facet, FOLD kClassF (edge_fbox for F_box); a DIEL-UNDECIDED
// edge read FOLD becomes DIEL and one read SMOOTH leaves the dielectric list; then the
// perimeter.
void ApplyFolds(EdgeClassification &c, FoldDecision &out)
{
  c.edge_facet.assign(c.edge.size(), 0);
  c.edge_fbox.assign(c.edge.size(), 0);
  std::vector<char> drop(c.diel_edge.size(), 0);
  for (const FoldReading &r : out.edges)
  {
    const auto e = static_cast<std::size_t>(r.edge);
    if (!r.diel)
    {
      c.edge_class[e] = (r.after == FoldAfter::kInterior) ? kClassInterior : kClassF;
      c.edge_facet[e] = (r.after == FoldAfter::kInterior);
      c.edge_fbox[e] = (r.after == FoldAfter::kFBox);
      continue;
    }
    drop[e] = (r.after == FoldAfter::kDropped);
    c.diel_class[e] = drop[e] ? c.diel_class[e] : kClassDiel;
  }
  DropDielEdges(c, drop);
  Perimeter(c, out.perimeter);
}

}  // namespace

// The cut of one triangle [base 12 classify.py:371-378]: for j = 0, 1, 2 and its next node,
// a node on the plane is taken; a side whose ends lie strictly apart is cut.
std::vector<Point3> CutTriangle(const std::array<Point3, 3> &P,
                                const std::array<double, 3> &h,
                                const std::array<int, 3> &side)
{
  std::vector<Point3> sec;
  for (std::size_t j = 0; j < 3; j++)
  {
    const std::size_t k = (j + 1) % 3;
    if (side[j] == 0)
    {
      sec.push_back(P[j]);
    }
    else if (side[j] * side[k] < 0)
    {
      const double f = h[j] / (h[j] - h[k]);
      sec.push_back({P[j][0] + f * (P[k][0] - P[j][0]), P[j][1] + f * (P[k][1] - P[j][1]),
                     P[j][2] + f * (P[k][2] - P[j][2])});
    }
  }
  return sec;
}

std::string FoldSectionsKernel(std::string_view item)
{
  SpreadReader in{item};
  const double X = in.Get<double>(), R = in.Get<double>();
  FoldGuard g(X, R);
  const int branch = in.Get<std::int32_t>();
  g.Restore(branch, GetMargins(in));
  const auto side = in.Get<std::array<std::int64_t, 2>>();
  const Flood f = GetFlood(in);
  SpreadWriter w;
  try
  {
    const FoldReading r = ReadFlood(g, f, side, X, R);
    w.Put<std::uint8_t>(0);
    PutReading(w, r);
  }
  catch (const FoldFormStop &err)  // the kinds ReadEdgeNamed names: the root names the edge
  {
    w.out.clear();
    w.Put<std::uint8_t>(1), w.PutBytes(err.what());
  }
  catch (const std::logic_error &err)
  {
    w.out.clear();
    w.Put<std::uint8_t>(2), w.PutBytes(err.what());
  }
  return std::move(w.out);
}

// THE FOLD DECISION (design note 7; FOLD-PIN version 2.1): every UNDECIDED edge read on the
// surface of the metal triangles, every DIEL-UNDECIDED edge on the interface surface (I2),
// in the order of their lists; then the classes after and the perimeter. With a spread the
// readings from the floods on are made over the ranks (ReadEdgesNamed).
FoldDecision DecideFolds(EdgeClassification &c, double X, double R,
                         const RootSpread *spread)
{
  FoldDecision out;
  if (std::count(c.edge_class.begin(), c.edge_class.end(), kClassUndecided) > 0)
  {
    std::vector<std::uint8_t> metal(c.triangle.size());
    for (std::size_t t = 0; t < metal.size(); t++)
    {
      metal[t] = (c.triangle_kind[t] & kKindMetal) ? 1 : 0;
    }
    Surface s =
        MakeSurface(c.node, c.triangle, c.edge, c.edge_tri_offsets, c.edge_tri, metal);
    std::vector<std::size_t> which;
    for (std::size_t e = 0; e < c.edge.size(); e++)
    {
      if (c.edge_class[e] == kClassUndecided)
      {
        which.push_back(e);
      }
    }
    ReadEdgesNamed(
        s, which.size(), [&](std::size_t k) { return which[k]; },
        [&](std::size_t k, FoldReading r)
        {
          const std::size_t e = which[k];
          r.edge = static_cast<std::int64_t>(e);
          r.ends = LexEnds(c.node, c.edge[e]);
          r.after = (r.answer == FoldAnswer::kSmooth) ? FoldAfter::kInterior
                    : FBox(c, e)                      ? FoldAfter::kFBox
                                                      : FoldAfter::kF;
          out.edges.push_back(std::move(r));
        },
        X, R, spread);
  }
  if (std::count(c.diel_class.begin(), c.diel_class.end(), kClassDielUndecided) > 0)
  {
    if (!std::is_sorted(c.surface_edge.begin(), c.surface_edge.end()))
    {
      FormStop("I2", "the interface surface's sub-edges are not in order");
    }
    Surface s = MakeSurface(c.node, c.surface_triangle, c.surface_edge,
                            c.surface_edge_tri_offsets, c.surface_edge_tri, {});
    std::vector<std::size_t> which;
    for (std::size_t i = 0; i < c.diel_edge.size(); i++)
    {
      if (c.diel_class[i] == kClassDielUndecided)
      {
        which.push_back(i);
      }
    }
    ReadEdgesNamed(
        s, which.size(),
        [&](std::size_t k) { return SubIndex(c.surface_edge, c.diel_edge[which[k]]); },
        [&](std::size_t k, FoldReading r)
        {
          const std::size_t i = which[k];
          r.edge = static_cast<std::int64_t>(i);
          r.diel = true;
          r.ends = LexEnds(c.node, c.diel_edge[i]);
          r.after =
              (r.answer == FoldAnswer::kSmooth) ? FoldAfter::kDropped : FoldAfter::kDiel;
          out.edges.push_back(std::move(r));
        },
        X, R, spread);
  }
  ApplyFolds(c, out);
  return out;
}

// THE CHAIN JOINS (design note 7.6): P1's BuildChains on the reclassified edges.
ChainSet RebuildChainsAfterFolds(const EdgeClassification &classification, double X,
                                 double R)
{
  return BuildChains(classification, X, R);
}

// N2-N3 (foldpin.plane_basis_pin after its z-plane test): i0 the first node in
// lexicographic order, k = min(i0, rows - 1), u = x[k + 1] - x[k] (cyclic), n = u x nm[k] /
// |u x nm[k]|; FP-NORM with g_n = max(gA, (gL / |u| + gA) / sin t), sin t = |u x nm[k]| /
// |u|; FP-NAXIS; e1 = (a - (a . n) n) / |.|, e2 = n x e1; planar = every node within tau_id
// of the plane.
PlaneFrame FrameOffZPlane(std::span<const double> x, std::span<const double> nm, double X,
                          double R)
{
  FoldGuard g(X, R);
  const std::size_t m = x.size() / 3, rows = nm.size() / 3;
  const auto node = [&](std::size_t i)
  { return Point3{x[3 * i], x[3 * i + 1], x[3 * i + 2]}; };
  std::size_t i0 = 0;
  for (std::size_t i = 1; i < m; i++)
  {
    const Point3 p = node(i), q = node(i0);
    i0 = std::lexicographical_compare(p.begin(), p.end(), q.begin(), q.end()) ? i : i0;
  }
  const std::size_t k = std::min(i0, rows - 1);
  const Point3 u = Sub(node((k + 1) % m), node(k));
  Point3 n = Cross(u, {nm[3 * k], nm[3 * k + 1], nm[3 * k + 2]});
  const double nn = Norm(n), lu = Norm(u);
  n = {n[0] / nn, n[1] / nn, n[2] / nn};
  const double gn = PyMax(g.gA, (g.gL / lu + g.gA) / PyMax(nn / lu, 1e-300));

  PlaneFrame f;
  f.sign = g.LexSign(kFP_NORM, n, gn);
  f.n = (f.sign >= 0) ? n : Point3{-n[0], -n[1], -n[2]};
  const int ax = g.Axis(kFP_NAXIS, f.n, gn);
  Point3 e1;
  for (int c = 0; c < 3; c++)
  {
    e1[c] = ((c == ax) ? 1.0 : 0.0) - f.n[ax] * f.n[c];
  }
  const double l1 = Norm(e1);
  f.e1 = {e1[0] / l1, e1[1] / l1, e1[2] / l1};
  f.e2 = Cross(f.n, f.e1);
  double far = std::abs(Dot(Sub(node(0), node(i0)), f.n));
  for (std::size_t r = 1; r < m; r++)
  {
    far = PyMax(far, std::abs(Dot(Sub(node(r), node(i0)), f.n)));
  }
  f.planar = far <= g.gL;
  f.margins = g.Margins();
  return f;
}

// foldpin.plane_basis_pin whole: N1 (max z - min z <= tau_id: a z plane, nothing read),
// then FrameOffZPlane.
PlaneFrame ChainPlaneFrame(std::span<const double> x, std::span<const double> nm, double X,
                           double R)
{
  double lo = std::numeric_limits<double>::infinity(), hi = -lo;
  for (std::size_t i = 2; i < x.size(); i += 3)
  {
    lo = std::min(lo, x[i]);
    hi = std::max(hi, x[i]);
  }
  if (x.empty() || hi - lo <= FilterTolerance(X, R))
  {
    PlaneFrame f;
    f.z_plane = true;
    return f;
  }
  return FrameOffZPlane(x, nm, X, R);
}

}  // namespace palace::identv2
