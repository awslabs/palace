// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2keys.hpp"
#include "identificationv2p3btypes.hpp"
#include "identificationv2stationlist.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <queue>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <fmt/format.h>

namespace palace::identv2
{

// CR-SUM (FRAME-F1X): the correctly rounded value (nearest, ties to even) of the EXACT sum
// of the finite terms, one bit pattern in any order: Shewchuk's non-overlapping partials
// with CPython's half-even correction (math.fsum's algorithm, as devcut/frame.py crsum
// writes it).
double CrSum(const std::vector<double> &xs)
{
  std::vector<double> p;
  for (double x : xs)
  {
    std::size_t i = 0;
    for (std::size_t j = 0; j < p.size(); j++)
    {
      double y = p[j];
      if (std::abs(x) < std::abs(y))
      {
        std::swap(x, y);
      }
      const double hi = x + y, lo = y - (hi - x);
      if (lo != 0.0)
      {
        p[i++] = lo;
      }
      x = hi;
    }
    p.resize(i);
    if (x != 0.0)
    {
      p.push_back(x);
    }
  }
  if (p.empty())
  {
    return 0.0;
  }
  std::size_t n = p.size() - 1;
  double hi = p[n], lo = 0.0;
  while (n > 0)
  {
    const double x = hi, y = p[--n];
    hi = x + y;
    lo = y - (hi - x);
    if (lo != 0.0)
    {
      break;
    }
  }
  if (n > 0 && ((lo < 0.0 && p[n - 1] < 0.0) || (lo > 0.0 && p[n - 1] > 0.0)))
  {
    const double y = lo * 2.0, x = hi + y;
    hi = (y == x - hi) ? x : hi;
  }
  return hi;
}

namespace
{

// THE FOLD (FRAME-F1X 1): (dx, dy) turned by the exact quarter turn into u > 0, v >= 0 (a
// zero written +0); none for (0, 0). The same for the four quarter turns of the layout.
std::optional<std::array<double, 2>> Fold(double dx, double dy)
{
  if (dx > 0.0 && dy >= 0.0)
  {
    return std::array<double, 2>{dx + 0.0, dy + 0.0};
  }
  if (dx <= 0.0 && dy > 0.0)
  {
    return std::array<double, 2>{dy + 0.0, -dx + 0.0};
  }
  if (dx < 0.0 && dy <= 0.0)
  {
    return std::array<double, 2>{-dx + 0.0, -dy + 0.0};
  }
  if (dx >= 0.0 && dy < 0.0)
  {
    return std::array<double, 2>{-dy + 0.0, dx + 0.0};
  }
  return std::nullopt;
}

// THE PSEUDO-ANGLE p = v / (u + v) of a folded direction (7 (a)'s last tie) and its
// UNWRAPPED bin bb in 0 .. kFrameBins (bin bb mod kFrameBins), MIRROR-EXACT (FRAME-F1X 2):
// the bin b of p_lo = min(u, v) / (u + v) in [0, 1/2] (x = p_lo N exact, its floor and
// fraction exact, an edge (2 i + 1) / 2^14 in the bin above it), reflected to N - b when
// v > u; a mirror (u, v) -> (v, u) forms the same p_lo, so its bin is N - bb exactly.
std::pair<double, std::int64_t> PseudoBin(const std::array<double, 2> &f)
{
  const double x = (std::min(f[0], f[1]) / (f[0] + f[1])) * static_cast<double>(kFrameBins);
  const double j = std::floor(x);
  const std::int64_t b = static_cast<std::int64_t>(j) + ((x - j >= 0.5) ? 1 : 0);
  return {f[1] / (f[0] + f[1]), (f[1] > f[0]) ? kFrameBins - b : b};
}

// A piece with a direction: its folded (u, v), its weight sqrt(u u + v v), its unwrapped
// bin.
struct FoldedPiece
{
  std::array<double, 2> f;
  double w;
  std::int64_t bb;
};

// The pieces of bins c - half .. c + half (mod kFrameBins), each IMAGED NEAR c by an exact
// turn across the wrap (FRAME-F1X 5): as it is, (v, -u) from above it, (-v, u) from below.
std::vector<FoldedPiece> Near(const std::vector<FoldedPiece> &P, std::int64_t c,
                              std::int64_t half)
{
  std::vector<FoldedPiece> out;
  for (const auto &q : P)
  {
    if (((q.bb - c + half) % kFrameBins + kFrameBins) % kFrameBins <= 2 * half)
    {
      const std::int64_t d = q.bb - c;
      out.push_back(q);
      out.back().f = (d > kFrameBins / 2)      ? std::array<double, 2>{q.f[1], -q.f[0]}
                     : (d < -(kFrameBins / 2)) ? std::array<double, 2>{-q.f[1], q.f[0]}
                                               : q.f;
    }
  }
  return out;
}

// The normalised length-weighted sum of the unit directions (the CR-SUMs of the imaged
// vectors), folded (FRAME-F1X 5).
std::array<double, 2> Axis(const std::vector<FoldedPiece> &near)
{
  std::vector<double> x, y;
  for (const auto &q : near)
  {
    x.push_back(q.f[0]);
    y.push_back(q.f[1]);
  }
  const double ax = CrSum(x), ay = CrSum(y), n = std::sqrt(ax * ax + ay * ay);
  return Fold(ax / n, ay / n).value();
}

std::vector<FoldedPiece> Pieces(std::span<const double> ab_um)
{
  std::vector<FoldedPiece> P;
  for (std::size_t k = 0; 4 * k + 3 < ab_um.size(); k++)
  {
    if (const auto f =
            Fold(ab_um[4 * k + 2] - ab_um[4 * k], ab_um[4 * k + 3] - ab_um[4 * k + 1]))
    {
      P.push_back(
          {*f, std::sqrt((*f)[0] * (*f)[0] + (*f)[1] * (*f)[1]), PseudoBin(*f).second});
    }
  }
  return P;
}

}  // namespace

std::uint8_t FileKCause(KCause cause)
{
  switch (cause)
  {
    case KCause::kNone:
      return 0;
    case KCause::kJunctionGap:
      return 1;
    case KCause::kOtherPlaneMetal:
      return 2;
    case KCause::kUndecided:
      return 4;
  }
  throw std::invalid_argument("FileKCause: not a KCause");
}

std::vector<std::array<double, 2>> LayoutAxes(std::span<const double> ab_um)
{
  const auto P = Pieces(ab_um);
  auto wrap = [](std::int64_t b) { return (b % kFrameBins + kFrameBins) % kFrameBins; };
  std::map<std::int64_t, std::vector<double>> bins;
  std::vector<double> all;
  for (const auto &q : P)
  {
    bins[wrap(q.bb)].push_back(q.w);
    all.push_back(q.w);
  }
  // THE PEAK SUMS (FRAME-F1X 3): H(c) the CR-SUM of the weights of bins c - 1 .. c + 1.
  std::map<std::int64_t, double> H;
  for (const auto &kv : bins)
  {
    for (std::int64_t c = kv.first - kFramePeakHalf; c <= kv.first + kFramePeakHalf; c++)
    {
      if (H.count(wrap(c)) != 0)
      {
        continue;
      }
      std::vector<double> w;
      for (std::int64_t k = c - kFramePeakHalf; k <= c + kFramePeakHalf; k++)
      {
        if (const auto it = bins.find(wrap(k)); it != bins.end())
        {
          w.insert(w.end(), it->second.begin(), it->second.end());
        }
      }
      H.emplace(wrap(c), CrSum(w));
    }
  }
  // THE SHARE, THE TWO PASSES, EQUAL PEAKS (FRAME-F1X 4-7 (a)): every peak of the largest
  // sum in ascending bin order; its distinct axes (choose_frame takes one by description).
  double top = 0.0;
  for (const auto &kv : H)
  {
    top = std::max(top, kv.second);
  }
  const double W = CrSum(all);
  std::vector<std::array<double, 2>> axes;
  for (const auto &[c, h] : H)
  {
    if (h != top)
    {
      continue;
    }
    auto near = Near(P, c, kFrameShareHalf);
    std::vector<double> wn;
    for (const auto &q : near)
    {
      wn.push_back(q.w);
    }
    if (kFrameShareInv * CrSum(wn) < W)
    {
      continue;
    }
    const auto e = Axis(near);
    near = Near(P, PseudoBin(e).second % kFrameBins, kFrameMeanHalf);
    const auto e1 = near.empty() ? e : Axis(near);
    if (std::find(axes.begin(), axes.end(), e1) == axes.end())
    {
      axes.push_back(e1);
    }
  }
  return axes;
}

std::array<std::array<double, 4>, 8>
CandidateFrames(const std::optional<std::array<double, 2>> &axis,
                const std::array<double, 4> &chord)
{
  std::array<double, 4> base = chord;
  if (axis)
  {
    base = {(*axis)[0], (*axis)[1], -(*axis)[1], (*axis)[0]};
  }
  else if ((base[0] * base[3]) - (base[1] * base[2]) < 0.0)
  {
    base[0] = -base[0];
    base[1] = -base[1];
  }
  std::array<std::array<double, 4>, 8> out;
  std::array<double, 4> M = base;
  for (int k = 0; k < 4; k++)
  {
    out[2 * k] = M;
    out[2 * k + 1] = {-M[0], -M[1], M[2], M[3]};
    // Each row turned by -90 deg (frame.py's base @ rot(-(k + 1) pi / 2).T, exact).
    M = {M[1], -M[0], M[3], -M[2]};
  }
  return out;
}

namespace
{

// The description's integers are kept as doubles (nearbyint's exact integer values;
// Python's round gives the same integers, unbounded): no conversion can overflow in the
// domain.
using DescriptionRow = std::tuple<int, double, double, double, double>;

// THE INPUT DOMAIN (FRAME-F1X 1; frame.check_domain): every value finite and 0 or of
// magnitude in [kFrameDomainLoUm, kFrameDomainHiUm] (positive: in it itself, R's rule), so
// that no square, quotient or sum on the rule's way under- or overflows; std::domain_error
// FRAME-DOMAIN otherwise (a type of its own: ProblemOf's catch of a box without segments
// does not take it).
void CheckFrameDomain(std::span<const double> values, const char *what,
                      bool positive = false)
{
  for (const double x : values)
  {
    const bool in = positive ? (kFrameDomainLoUm <= x && x <= kFrameDomainHiUm)
                             : (x == 0.0 || (kFrameDomainLoUm <= std::abs(x) &&
                                             std::abs(x) <= kFrameDomainHiUm));
    if (!in)
    {
      throw std::domain_error(fmt::format("FRAME-DOMAIN: {} holds {}", what, x));
    }
  }
}

// frame.description: the pieces in the frame (O, M) in R, reversed under a reflection,
// snapped to kFrameDescriptionSnapR (np.round: half to even), sorted.
std::vector<DescriptionRow> Description(std::span<const double> ab_um,
                                        std::span<const std::uint8_t> lab,
                                        const std::array<double, 2> &O,
                                        const std::array<double, 4> &M, double R_um)
{
  const bool reflect = M[0] * M[3] - M[1] * M[2] < 0.0;
  auto q = [](double x) { return std::nearbyint(x / 1e-3); };
  std::vector<DescriptionRow> rows;
  rows.reserve(lab.size());
  for (std::size_t k = 0; k < lab.size(); k++)
  {
    std::array<double, 4> p;
    for (int e = 0; e < 2; e++)
    {
      const double x = ab_um[4 * k + 2 * e] - O[0], y = ab_um[4 * k + 2 * e + 1] - O[1];
      p[2 * e] = (x * M[0] + y * M[1]) / R_um;
      p[2 * e + 1] = (x * M[2] + y * M[3]) / R_um;
    }
    const int a = reflect ? 2 : 0, b = reflect ? 0 : 2;
    rows.emplace_back(lab[k], q(p[a]), q(p[a + 1]), q(p[b]), q(p[b + 1]));
  }
  std::sort(rows.begin(), rows.end());
  return rows;
}

}  // namespace

FrameChoice FrameF1(std::span<const double> ab_um, std::span<const std::uint8_t> lab,
                    const std::array<double, 2> &O, const std::array<double, 4> &chord,
                    double R_um)
{
  if (ab_um.size() != 4 * lab.size())
  {
    throw std::invalid_argument("FrameF1: four numbers a piece and one label each");
  }
  CheckFrameDomain(ab_um, "the pieces");
  CheckFrameDomain(O, "O");
  CheckFrameDomain(chord, "the chord");
  CheckFrameDomain(std::span<const double>(&R_um, 1), "R", true);
  FrameChoice out;
  const auto axes = LayoutAxes(ab_um);
  std::vector<std::optional<std::array<double, 2>>> options(axes.begin(), axes.end());
  options.resize(std::max<std::size_t>(options.size(), 1));  // none: the chord frame
  out.axes = static_cast<int>(axes.size());
  // Of several axes (FRAME-F1X 7 (a)) the smallest description, then the smallest p.
  std::pair<std::vector<DescriptionRow>, double> best;
  for (const auto &e : options)
  {
    const auto frames = CandidateFrames(e, chord);
    std::array<std::vector<DescriptionRow>, 8> keys;
    int j = -1;
    for (int i = 0; i < 8; i++)
    {
      keys[i] = Description(ab_um, lab, O, frames[i], R_um);
      j = (j < 0 || keys[i] < keys[j]) ? i : j;
    }
    std::pair<std::vector<DescriptionRow>, double> rank(keys[j],
                                                        e ? PseudoBin(*e).first : 0.0);
    if (out.candidate < 0 || rank < best)
    {
      best = std::move(rank);
      out.candidate = j, out.M = frames[j], out.layout_axis = e.has_value();
      out.axis = e.value_or(std::array<double, 2>{0.0, 0.0});
      out.ties = 0;
      for (int i = 0; i < 8; i++)
      {
        out.ties += (i != j && keys[i] == keys[j]) ? 1 : 0;
      }
    }
  }
  return out;
}

KRecord KRecordOf(const std::vector<std::vector<std::array<double, 2>>> &S_um,
                  const std::array<double, 2> &O, const std::array<double, 4> &M,
                  double R_um)
{
  // devcut/localdev.py snap: np.round(x / SNAP_UM) * SNAP_UM, leaving with +0.0.
  CheckFrameDomain(O, "O");
  CheckFrameDomain(std::span<const double>(&R_um, 1), "R", true);
  for (const auto &s : S_um)
  {
    if (!s.empty())
    {
      CheckFrameDomain(std::span<const double>(s.front().data(), 2 * s.size()), "S");
    }
  }
  auto snap = [](double x)
  { return std::nearbyint(x / kFrameSnapUm) * kFrameSnapUm + 0.0; };
  double cb[4] = {0.0, 0.0, 0.0, 0.0};
  bool any = false;
  for (const auto &s : S_um)
  {
    std::vector<std::array<double, 2>> f(s.size());
    for (std::size_t j = 0; j < s.size(); j++)
    {
      const double x = s[j][0] - O[0], y = s[j][1] - O[1];
      f[j] = {snap(x * M[0] + y * M[1]), snap(x * M[2] + y * M[3])};
    }
    for (std::size_t j = 0; j + 1 < f.size(); j++)
    {
      const double dx = f[j + 1][0] - f[j][0], dy = f[j + 1][1] - f[j][1];
      if (!(std::sqrt(dx * dx + dy * dy) > 1e-9))
      {
        continue;
      }
      for (const auto &e : {f[j], f[j + 1]})
      {
        cb[0] = any ? std::min(cb[0], e[0]) : e[0];
        cb[1] = any ? std::max(cb[1], e[0]) : e[0];
        cb[2] = any ? std::min(cb[2], e[1]) : e[1];
        cb[3] = any ? std::max(cb[3], e[1]) : e[1];
        any = true;
      }
    }
  }
  if (!any)
  {
    throw std::invalid_argument(
        "KRecordOf: the claim holds no segment longer than 1e-9 um");
  }
  KRecord k;
  k.K = kOneModeCount;
  k.cause = KCause::kUndecided;
  k.frame_M = M;
  k.frame_O = O;
  k.w_um = kWallMovesUm;
  const double g = 3.0 * R_um + kCutPadUm;
  k.box = {cb[0] - g - kWallMovesUm, cb[1] + g + kWallMovesUm, cb[2] - g - kWallMovesUm,
           cb[3] + g + kWallMovesUm};
  int c = 0;
  for (const double x : {k.box[0], k.box[1]})
  {
    for (const double y : {k.box[2], k.box[3]})
    {
      k.corners[c++] = k.frame_O[0] + (x * k.frame_M[0] + y * k.frame_M[2]);
      k.corners[c++] = k.frame_O[1] + (x * k.frame_M[1] + y * k.frame_M[3]);
    }
  }
  return k;
}

namespace
{
// The reference's seg_dist (problem.py:31-36): the distance from (px, py) to the segment s.
double PointSegment(double px, double py, const std::array<double, 4> &s)
{
  const double dx = s[2] - s[0], dy = s[3] - s[1];
  const double L2 = std::max(dx * dx + dy * dy, 1e-300);
  const double t = std::clamp(((px - s[0]) * dx + (py - s[1]) * dy) / L2, 0.0, 1.0);
  const double qx = px - (s[0] + t * dx), qy = py - (s[1] + t * dy);
  return std::sqrt(qx * qx + qy * qy);
}
// The distance from (px, py) to a box (0 inside it): a lower bound of its segments'.
double BoxDistance(double px, double py, const std::array<double, 4> &b)
{
  const double dx = std::max({b[0] - px, 0.0, px - b[2]});
  const double dy = std::max({b[1] - py, 0.0, py - b[3]});
  return std::sqrt(dx * dx + dy * dy);
}
// The tree over sheet.order[lo, hi) (node `at`): its box; split at the median of the boxes'
// centres along the box's longer side (ties by the segment's index) above kSheetLeaf.
void BuildTree(PlanSheet &s, std::int32_t at, std::int32_t lo, std::int32_t hi)
{
  std::array<double, 4> b = {
      std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity(),
      -std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity()};
  for (std::int32_t k = lo; k < hi; k++)
  {
    const auto &q = s.seg[s.order[k]];
    b = {std::min({b[0], q[0], q[2]}), std::min({b[1], q[1], q[3]}),
         std::max({b[2], q[0], q[2]}), std::max({b[3], q[1], q[3]})};
  }
  s.tree[at].box = b;
  s.tree[at].lo = lo;
  s.tree[at].hi = hi;
  if (hi - lo <= kSheetLeaf)
  {
    return;
  }
  const int axis = (b[2] - b[0] >= b[3] - b[1]) ? 0 : 1;
  const std::int32_t mid = lo + (hi - lo) / 2;
  auto centre = [&](std::int32_t k) { return s.seg[k][axis] + s.seg[k][axis + 2]; };
  std::nth_element(s.order.begin() + lo, s.order.begin() + mid, s.order.begin() + hi,
                   [&](std::int32_t u, std::int32_t v)
                   { return std::make_pair(centre(u), u) < std::make_pair(centre(v), v); });
  const auto left = static_cast<std::int32_t>(s.tree.size());
  s.tree.resize(s.tree.size() + 2);
  s.tree[at].left = left;
  s.tree[at].right = left + 1;
  BuildTree(s, left, lo, mid);
  BuildTree(s, left + 1, mid, hi);
}
}  // namespace

PlanSheet SheetOf(const std::vector<split::SplitChain> &chains,
                  const std::vector<std::int32_t> &conductor_of_subedge, std::int32_t layer,
                  double z)
{
  PlanSheet s;
  s.z = z;
  for (const split::SplitChain &c : chains)
  {
    const std::size_t n = c.x.size();
    if (c.layer != layer || n < 2)
    {
      continue;
    }
    if (!std::isfinite(c.n_metal0[0]) || !std::isfinite(c.n_metal0[1]) ||
        !std::all_of(c.x.begin(), c.x.end(), [](const split::Point3 &p)
                     { return std::isfinite(p[0]) && std::isfinite(p[1]); }))
    {
      throw std::invalid_argument("SheetOf: a chain's node or metal normal is not finite");
    }
    const double ux = c.x[1][0] - c.x[0][0], uy = c.x[1][1] - c.x[0][1];
    const std::int8_t side = (ux * c.n_metal0[1] - uy * c.n_metal0[0] > 0.0) ? 1 : -1;
    if (c.seg_subedge.size() != (c.loop ? n : n - 1))
    {
      throw std::invalid_argument("SheetOf: a chain's seg_subedge is not one per segment");
    }
    for (std::size_t k = 0; k < (c.loop ? n : n - 1); k++)
    {
      const split::Point3 &a = c.x[k], &b = c.x[(k + 1) % n];
      if (a[0] == b[0] && a[1] == b[1])
      {
        continue;
      }
      const std::int64_t e = c.seg_subedge[k];
      s.seg.push_back({a[0], a[1], b[0], b[1]});
      s.cond.push_back(e >= 0 ? conductor_of_subedge.at(e) : -1);
      s.side.push_back(side);
    }
  }
  s.order.resize(s.seg.size());
  for (std::size_t k = 0; k < s.seg.size(); k++)
  {
    s.order[k] = static_cast<std::int32_t>(k);
  }
  s.tree.resize(1);
  BuildTree(s, 0, 0, static_cast<std::int32_t>(s.seg.size()));
  return s;
}

ProbeRead ReadProbe(const PlanSheet &s, const std::array<double, 2> &x, double R)
{
  ProbeRead out;
  out.d = std::numeric_limits<double>::infinity();
  if (s.seg.empty())
  {
    return out;
  }
  // Best first over the tree; a node is opened while its box lies within the tie bound of
  // the nearest segment met so far (the bound taken twice: a margin for the box's
  // rounding).
  const auto bound = [R](double d) { return d * (1.0 + 1e-9) + 1e-12 * R; };
  using Item = std::pair<double, std::int32_t>;
  std::vector<Item> met;  // (d, segment), every segment of an opened leaf
  std::priority_queue<Item, std::vector<Item>, std::greater<Item>> open;
  open.emplace(BoxDistance(x[0], x[1], s.tree[0].box), 0);
  while (!open.empty() && open.top().first <= bound(bound(out.d)))
  {
    const PlanSheetNode &nd = s.tree[open.top().second];
    open.pop();
    if (nd.left >= 0)
    {
      open.emplace(BoxDistance(x[0], x[1], s.tree[nd.left].box), nd.left);
      open.emplace(BoxDistance(x[0], x[1], s.tree[nd.right].box), nd.right);
      continue;
    }
    for (std::int32_t k = nd.lo; k < nd.hi; k++)
    {
      met.emplace_back(PointSegment(x[0], x[1], s.seg[s.order[k]]), s.order[k]);
      out.d = std::min(out.d, met.back().first);
    }
  }
  // The tie (P6-R81) in the sheet's order; its signed offsets' CR-SUM decides the side.
  std::sort(met.begin(), met.end(),
            [](const Item &u, const Item &v) { return u.second < v.second; });
  const double tie = bound(out.d);
  std::vector<double> c;
  std::int32_t first = -1;
  for (const auto &[d, i] : met)
  {
    const auto &q = s.seg[i];
    const double ux = q[2] - q[0], uy = q[3] - q[1];
    if (d <= tie)
    {
      c.push_back(s.side[i] * ((ux * (x[1] - q[1]) - uy * (x[0] - q[0])) /
                               std::sqrt(ux * ux + uy * uy)));
    }
    if (first < 0 && d == out.d)
    {
      first = i;
    }
  }
  out.metal = CrSum(c) > 0.0;
  out.cond = out.metal ? s.cond[first] : -1;
  return out;
}

namespace
{
// The reference's _seg_seg (modelkey.py:87-108) of segments p and q: 0 where they cross,
// else the least of the four end-to-segment distances.
double SegSeg(const std::array<double, 4> &p, const std::array<double, 4> &q)
{
  const double rx = p[2] - p[0], ry = p[3] - p[1], sx = q[2] - q[0], sy = q[3] - q[1];
  const double den = rx * sy - ry * sx, wx = q[0] - p[0], wy = q[1] - p[1];
  if (den != 0.0)
  {
    const double tp = (wx * sy - wy * sx) / den, tq = (wx * ry - wy * rx) / den;
    if (tp >= 0.0 && tp <= 1.0 && tq >= 0.0 && tq <= 1.0)
    {
      return 0.0;
    }
  }
  return std::min({PointSegment(q[0], q[1], p), PointSegment(q[2], q[3], p),
                   PointSegment(p[0], p[1], q), PointSegment(p[2], p[3], q)});
}
// The plan distance of a piece to the polylines S (_segs_to_poly; a one-node polyline a
// point).
double PieceToS(const std::array<double, 4> &q,
                const std::vector<std::vector<split::Point2>> &S)
{
  double d = std::numeric_limits<double>::infinity();
  for (const auto &s : S)
  {
    if (s.size() == 1)
    {
      d = std::min(d, PointSegment(s[0][0], s[0][1], q));
    }
    for (std::size_t k = 0; k + 1 < s.size(); k++)
    {
      d = std::min(d, SegSeg({s[k][0], s[k][1], s[k + 1][0], s[k + 1][1]}, q));
    }
  }
  return d;
}
// A frame (rows e1, e2) of the unit axis (ex, ey): e1 scaled by s1, e2 = e1 turned by +90
// deg (e3 x e1) scaled by s2.
std::array<double, 4> FrameOf(double ex, double ey, double s1, double s2)
{
  return {s1 * ex, s1 * ey, s2 * -ey, s2 * ex};
}
// A window's origin and frames (ProblemOf's statement; the reference's window_frames and
// dedup._frames with the sheet normal +z); isotropic as its moment's test decides.
struct WindowFrameSet
{
  std::array<double, 2> O = {};
  std::vector<std::array<double, 4>> M;
  bool isotropic = false;
};
WindowFrameSet WindowFrames(const std::vector<std::vector<split::Point2>> &S)
{
  std::vector<std::array<double, 4>> seg;
  for (const auto &s : S)
  {
    for (std::size_t k = 0; k + 1 < s.size(); k++)
    {
      seg.push_back({s[k][0], s[k][1], s[k + 1][0], s[k + 1][1]});
    }
  }
  std::vector<double> L, mx, my, xx, xy, yy;
  for (const auto &q : seg)
  {
    const double dx = q[2] - q[0], dy = q[3] - q[1];
    L.push_back(std::sqrt(dx * dx + dy * dy));
    mx.push_back((q[0] + q[2]) / 2.0 * L.back());
    my.push_back((q[1] + q[3]) / 2.0 * L.back());
  }
  WindowFrameSet out;
  const double W = std::max(CrSum(L), 1e-300);
  out.O = {CrSum(mx) / W, CrSum(my) / W};
  for (std::size_t k = 0; k < seg.size(); k++)
  {
    const double ax = seg[k][0] - out.O[0], ay = seg[k][1] - out.O[1],
                 bx = seg[k][2] - out.O[0], by = seg[k][3] - out.O[1], l = L[k];
    xx.push_back(l * (ax * ax + bx * bx + 0.5 * (ax * bx + bx * ax)) / 3.0);
    xy.push_back(l * (ax * ay + bx * by + 0.5 * (ax * by + bx * ay)) / 3.0);
    yy.push_back(l * (ay * ay + by * by + 0.5 * (ay * by + by * ay)) / 3.0);
  }
  const double sxx = CrSum(xx), sxy = CrSum(xy), syy = CrSum(yy);
  const double h = (sxx - syy) / 2.0, r = std::sqrt(h * h + sxy * sxy);
  const double w2 = (sxx + syy) / 2.0 + r;
  out.isotropic = 2.0 * r <= 1e-6 * std::max(std::abs(w2), 1e-300);
  const std::array<double, 2> v = {w2 - syy, sxy}, u = {sxy, w2 - sxx};
  const double nv = v[0] * v[0] + v[1] * v[1], nu = u[0] * u[0] + u[1] * u[1];
  const std::array<double, 2> &e = nv >= nu ? v : u;
  const double ne = std::sqrt(std::max(nv, nu));
  std::vector<std::array<double, 2>> axes = {
      ne > 0.0 ? std::array<double, 2>{e[0] / ne, e[1] / ne}
               : std::array<double, 2>{1.0, 0.0}};
  for (std::size_t k = 0; out.isotropic && k < seg.size(); k++)
  {
    const double dx = seg[k][2] - seg[k][0], dy = seg[k][3] - seg[k][1];
    const double nd = std::sqrt(dx * dx + dy * dy);
    const bool fresh =
        nd > 0.0 &&
        std::all_of(
            axes.begin(), axes.end(), [&](const std::array<double, 2> &q)
            { return std::abs(std::abs(dx * q[0] + dy * q[1]) / nd - 1.0) > 1e-9; });
    if (fresh)
    {
      axes.push_back({dx / nd, dy / nd});
    }
  }
  std::vector<std::array<double, 4>> seen;
  for (const auto &a : axes)
  {
    for (const double s1 : {1.0, -1.0})
    {
      for (const double s2 : {1.0, -1.0})
      {
        const std::array<double, 4> M = FrameOf(a[0], a[1], s1, s2);
        std::array<double, 4> key;
        std::transform(M.begin(), M.end(), key.begin(),
                       [](double x) { return std::nearbyint(x * 1e9) / 1e9; });
        if (std::find(seen.begin(), seen.end(), key) == seen.end())
        {
          seen.push_back(key);
          out.M.push_back(M);
        }
      }
    }
  }
  return out;
}
}  // namespace

std::array<double, 2> CornerOrigin(const split::SplitChain &chain,
                                   const split::CornerMember &member)
{
  const split::Point3 p = split::ChainPosition(chain, 0.5 * (member.ga + member.gb));
  return {p[0], p[1]};
}

std::vector<std::size_t> KeptPieces(const split::CutProblem &cp, double R)
{
  std::vector<std::size_t> kept;
  for (std::size_t k = 0; k < cp.A.size(); k++)
  {
    const double dx = cp.B[k][0] - cp.A[k][0], dy = cp.B[k][1] - cp.A[k][1];
    if (std::sqrt(dx * dx + dy * dy) > 1e-9 * R)
    {
      kept.push_back(k);
    }
  }
  return kept;
}

double FlushBelowDomain(double v)
{
  return v != 0.0 && std::abs(v) < 0x1p-100 ? 0.0 : v;
}

ProblemCause ProblemOf(const split::CutProblem &cp, const ProblemInputs &in, Problem3D &out)
{
  out = Problem3D{};
  if (cp.refused_own_count)
  {
    return ProblemCause::kOwnCount;
  }
  if (cp.family == split::kFamilyCorner && in.loop_model)
  {
    return ProblemCause::kLoopKind;
  }
  const bool facing = !std::isnan(cp.zf);
  if (in.own == nullptr || (facing && in.facing == nullptr) || cp.S.empty() ||
      !(in.R > 0.0))
  {
    throw std::invalid_argument("ProblemOf: a sheet, S or R is missing");
  }
  if (std::any_of(cp.S.begin(), cp.S.end(), [](const auto &s) { return s.empty(); }) ||
      cp.B.size() != cp.A.size() || cp.lab.size() != cp.A.size() ||
      cp.cond.size() != cp.A.size())
  {
    throw std::invalid_argument(
        "ProblemOf: an empty polyline in S, or A, B, lab and cond of other sizes");
  }
  // Every coordinate the problem reads is finite (an input error otherwise, as above): the
  // nodes of S, the piece ends, a corner's origin (a window's is not read) and, with a
  // facing sheet, its plane and dz_R (read only with one).
  const auto finite2 = [](const split::Point2 &p)
  { return std::isfinite(p[0]) && std::isfinite(p[1]); };
  if (!std::all_of(cp.S.begin(), cp.S.end(), [&](const auto &s)
                   { return std::all_of(s.begin(), s.end(), finite2); }) ||
      !std::all_of(cp.A.begin(), cp.A.end(), finite2) ||
      !std::all_of(cp.B.begin(), cp.B.end(), finite2) ||
      (cp.family == split::kFamilyCorner && !finite2(in.corner_O)) ||
      (facing && !(std::isfinite(cp.zf) && std::isfinite(cp.dz_R))))
  {
    throw std::invalid_argument("ProblemOf: a node of S, a piece end, the corner's origin, "
                                "zf or dz_R is not finite");
  }
  // The radius in um is the caller's (the profile's literal, P6-R93), never R x to_um.
  if (!(in.R_um > 0.0) || !(std::abs(in.R * cp.to_um - in.R_um) <= 1e-9 * in.R_um))
  {
    throw std::invalid_argument("ProblemOf: R and R_um do not name one radius");
  }
  const double R = in.R, to_um = cp.to_um, R_um = in.R_um, cut_R = 3.0 + kCutPadUm / R_um;
  const auto length = [](double ax, double ay, double bx, double by)
  { return std::sqrt((bx - ax) * (bx - ax) + (by - ay) * (by - ay)); };
  bool long_segment = false;
  for (const auto &s : cp.S)
  {
    for (std::size_t k = 0; k + 1 < s.size(); k++)
    {
      const double l = length(s[k][0], s[k][1], s[k + 1][0], s[k + 1][1]);
      long_segment = long_segment || l > 1e-9 * R;
    }
  }
  const split::Point2 &f = cp.S.front().front(), &g = cp.S.front().back();
  if (!long_segment || (cp.family == split::kFamilyCorner && f[0] == g[0] && f[1] == g[1]))
  {
    return ProblemCause::kDegenerateS;
  }
  // The kept pieces (longer than 1e-9 R) with P5's labels and conductors, and their depths.
  std::vector<std::array<double, 4>> piece;
  for (const std::size_t k : KeptPieces(cp, R))
  {
    piece.push_back({cp.A[k][0], cp.A[k][1], cp.B[k][0], cp.B[k][1]});
    out.lab.push_back(static_cast<std::uint8_t>(cp.lab[k]));
    out.cond.push_back(cp.cond[k]);
    out.maxdepth.push_back(cut_R - PieceToS(piece.back(), cp.S) / R);
  }
  out.kind = in.kind;
  out.profile = in.profile;
  out.dz = facing ? cp.dz_R : std::numeric_limits<double>::quiet_NaN();
  out.cut_R = cut_R;
  out.own = cp.own;
  // A reading (3.4): the pieces and S in the frame (R; reversed under a reflection), then
  // the probes' occupancy per sheet (0 own, 1 facing) at O + R (x e1 + y e2).
  const auto read = [&](const std::array<double, 2> &O, const std::array<double, 4> &M)
  {
    Reading3D r;
    r.O = {O[0] * to_um, O[1] * to_um};
    r.M = M;
    const bool rev = M[0] * M[3] - M[1] * M[2] < 0.0;
    // A non-zero coordinate below the input domain is written +0.0 (FlushBelowDomain).
    const auto tf = [&](double x, double y, std::vector<double> &to)
    {
      to.push_back(FlushBelowDomain(((x - O[0]) * M[0] + (y - O[1]) * M[1]) / R));
      to.push_back(FlushBelowDomain(((x - O[0]) * M[2] + (y - O[1]) * M[3]) / R));
    };
    for (const auto &q : piece)
    {
      tf(q[rev ? 2 : 0], q[rev ? 3 : 1], r.a);
      tf(q[rev ? 0 : 2], q[rev ? 1 : 3], r.b);
    }
    r.s_off.push_back(0);
    for (const auto &s : cp.S)
    {
      for (std::size_t k = 0; k < s.size(); k++)
      {
        const split::Point2 &p = s[rev ? s.size() - 1 - k : k];
        tf(p[0], p[1], r.s);
      }
      r.s_off.push_back(static_cast<std::int64_t>(r.s.size() / 2));
    }
    for (int k = 0; k < kProbeCount; k++)
    {
      const std::array<double, 2> pr = ProbePoint(k);
      const std::array<double, 2> x = {O[0] + R * (pr[0] * M[0] + pr[1] * M[2]),
                                       O[1] + R * (pr[0] * M[1] + pr[1] * M[3])};
      for (int j = 0; j < 2; j++)
      {
        const PlanSheet *sheet = j == 0 ? in.own : (facing ? in.facing : nullptr);
        const ProbeRead q = sheet ? ReadProbe(*sheet, x, R) : ProbeRead{};
        const bool own = std::find(cp.own.begin(), cp.own.end(), q.cond) != cp.own.end();
        r.occ[2 * k + j] = !sheet    ? kOccupancyUnread
                           : q.metal ? static_cast<std::int8_t>(own ? kKindOwn : kKindOther)
                                     : kOccupancySubstrate;
        r.dn[2 * k + j] = sheet ? q.d / R : std::numeric_limits<double>::infinity();
        r.oc[2 * k + j] = q.metal ? q.cond : -1;
      }
    }
    return r;
  };
  // THE READINGS (3.3) and the K record about reading 0 (P6p's box record).
  std::array<double, 2> O = in.corner_O;
  std::vector<std::array<double, 4>> frames;
  if (cp.family == split::kFamilyCorner)
  {
    const double dx = g[0] - f[0], dy = g[1] - f[1], n = std::sqrt(dx * dx + dy * dy);
    frames = {FrameOf(dx / n, dy / n, 1.0, 1.0), FrameOf(dx / n, dy / n, -1.0, 1.0)};
  }
  else
  {
    WindowFrameSet w = WindowFrames(cp.S);
    O = w.O;
    frames = std::move(w.M);
  }
  for (const auto &M : frames)
  {
    out.readings.push_back(read(O, M));
  }
  std::vector<double> ab_um;
  for (const auto &q : piece)
  {
    ab_um.insert(ab_um.end(), {q[0] * to_um, q[1] * to_um, q[2] * to_um, q[3] * to_um});
  }
  std::vector<std::vector<std::array<double, 2>>> S_um;
  for (const auto &s : cp.S)
  {
    S_um.emplace_back();
    for (const auto &p : s)
    {
      S_um.back().push_back({p[0] * to_um, p[1] * to_um});
    }
  }
  const Reading3D &r0 = out.readings.front();
  const FrameChoice fc = FrameF1(ab_um, out.lab, r0.O, r0.M, R_um);
  try
  {
    out.k = KRecordOf(S_um, r0.O, fc.M, R_um);
  }
  catch (const std::invalid_argument &)  // S has no segment beyond the snap: no box
  {
    out = Problem3D{};
    return ProblemCause::kDegenerateS;
  }
  const std::string failed = CheckProblem3D(out);
  // A coordinate still outside the domain (above 2^100 R, not finite): DOMAIN, counted (the
  // plan's pairs.check_problem3d 'domain'). The other checks hold by construction: sizes,
  // own and labels are built above, cut_R from R > 0, dz from two planes of the mesh, the
  // profile from P3's finite numbers, the probes from finite coordinates: logic_error.
  if (failed.ends_with("a coordinate outside the input domain"))
  {
    out = Problem3D{};
    return ProblemCause::kDomain;
  }
  if (!failed.empty())
  {
    throw std::logic_error("ProblemOf: " + failed);
  }
  return ProblemCause::kFormed;
}

SheetSideRead SheetSideOf(std::span<const SheetFace> faces,
                          const std::function<std::array<double, 3>(int)> &permittivity)
{
  SheetSideRead out;
  const auto sorted = [&permittivity](int m)
  {
    std::array<double, 3> e = permittivity(m);
    std::sort(e.begin(), e.end());
    return e;
  };
  for (const SheetFace &f : faces)
  {
    if (f.m0 < 0 || f.m1 < 0)
    {
      out.one_volume++;
      continue;
    }
    // Below and above the sheet (element[0] lies opposite the winding's normal).
    const std::array<double, 3> e0 = sorted(f.nz > 0 ? f.m0 : f.m1),
                                e1 = sorted(f.nz > 0 ? f.m1 : f.m0);
    const int lower = (f.nz == 0 || e0 == e1) ? 0 : LowerSide(e0, e1);
    (lower > 0 ? out.below : (lower < 0 ? out.above : out.none))++;
  }
  const bool one = out.none == 0 && (out.below == 0) != (out.above == 0);
  out.side = one ? (out.below > 0 ? -1 : 1) : 0;
  return out;
}

std::vector<SheetFace> JoinCrackCopies(std::span<const SheetFace> copies, bool &joined)
{
  joined = copies.size() == 2 && copies[0].m0 >= 0 && copies[0].m1 < 0 &&
           copies[1].m0 >= 0 && copies[1].m1 < 0 && copies[0].nz * copies[1].nz == -1;
  if (!joined)
  {
    return {copies.begin(), copies.end()};
  }
  const SheetFace &up = copies[0].nz > 0 ? copies[0] : copies[1],
                  &down = copies[0].nz > 0 ? copies[1] : copies[0];
  return {SheetFace{1, up.m0, down.m0}};
}

OwnerOutcome FormOwnerProblem(const split::CutProblem &cp, std::uint8_t owner_flags,
                              const ProblemInputs &in, std::span<const SheetFace> faces,
                              const std::function<std::array<double, 3>(int)> &permittivity,
                              Problem3D &out, SheetSideRead &side, OwnerCounts &counts)
{
  out = Problem3D{};
  side = SheetSideRead{};
  OwnerOutcome o = OwnerOutcome::kFormed;
  if (owner_flags & kClaimStationCheck)
  {
    o = OwnerOutcome::kStationCheck;
    counts.open_face += (owner_flags & kClaimOpenFace) ? 1 : 0;
  }
  else if (const ProblemCause c = ProblemOf(cp, in, out); c != ProblemCause::kFormed)
  {
    o = c == ProblemCause::kOwnCount      ? OwnerOutcome::kOwnCount
        : c == ProblemCause::kLoopKind    ? OwnerOutcome::kLoopKind
        : c == ProblemCause::kDegenerateS ? OwnerOutcome::kDegenerateS
                                          : OwnerOutcome::kDomain;
  }
  else if (side = SheetSideOf(faces, permittivity); side.side == 0)
  {
    o = OwnerOutcome::kSheetSide;
  }
  if (o != OwnerOutcome::kFormed)
  {
    out = Problem3D{};
  }
  counts.outcome[static_cast<std::size_t>(o)]++;
  return o;
}

}  // namespace palace::identv2
