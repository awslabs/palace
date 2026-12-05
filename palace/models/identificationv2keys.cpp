// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2keys.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>
#include <tuple>
#include <utility>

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

// THE PSEUDO-ANGLE p = v / (u + v) of a folded direction and its UNWRAPPED bin bb in 0 ..
// kFrameBins (bin bb mod kFrameBins; an edge (2 i + 1) / 2^14 in the bin above it): x = p N
// exact, its floor and fraction exact (FRAME-F1X 2).
std::pair<double, std::int64_t> PseudoBin(const std::array<double, 2> &f)
{
  const double p = f[1] / (f[0] + f[1]);
  const double x = p * static_cast<double>(kFrameBins);
  const double j = std::floor(x);
  return {p, static_cast<std::int64_t>(j) + ((x - j >= 0.5) ? 1 : 0)};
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

using DescriptionRow =
    std::tuple<int, std::int64_t, std::int64_t, std::int64_t, std::int64_t>;

// frame.description: the pieces in the frame (O, M) in R, reversed under a reflection,
// snapped to kFrameDescriptionSnapR (np.round: half to even), sorted.
std::vector<DescriptionRow> Description(std::span<const double> ab_um,
                                        std::span<const std::uint8_t> lab,
                                        const std::array<double, 2> &O,
                                        const std::array<double, 4> &M, double R_um)
{
  const bool reflect = M[0] * M[3] - M[1] * M[2] < 0.0;
  auto q = [](double x) { return static_cast<std::int64_t>(std::nearbyint(x / 1e-3)); };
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

}  // namespace palace::identv2
