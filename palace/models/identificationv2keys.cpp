// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2keys.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <tuple>

namespace palace::identv2
{

namespace
{

// numpy's floored remainder (np.mod, Python's %): the sign of the divisor; a zero keeps it.
double FlooredMod(double a, double b)
{
  double m = std::fmod(a, b);
  if (m != 0.0)
  {
    if ((b < 0.0) != (m < 0.0))
    {
      m += b;
    }
  }
  else
  {
    m = std::copysign(0.0, b);
  }
  return m;
}

// numpy's pairwise summation of a contiguous float64 array (np.sum, np.average's sums):
// below 8 terms in order; up to 128 with eight accumulators; above, halved at a multiple
// of 8. Its bits are numpy's (frame.py's sums set the dominant share and the mean angle).
double PairwiseSum(const double *a, std::size_t n)
{
  if (n < 8)
  {
    double res = 0.0;
    for (std::size_t i = 0; i < n; i++)
    {
      res += a[i];
    }
    return res;
  }
  if (n <= 128)
  {
    double r[8];
    for (int j = 0; j < 8; j++)
    {
      r[j] = a[j];
    }
    std::size_t i = 8;
    for (; i < n - (n % 8); i += 8)
    {
      for (int j = 0; j < 8; j++)
      {
        r[j] += a[i + j];
      }
    }
    double res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
    for (; i < n; i++)
    {
      res += a[i];
    }
    return res;
  }
  std::size_t n2 = n / 2;
  n2 -= n2 % 8;
  return PairwiseSum(a, n2) + PairwiseSum(a + n2, n - n2);
}

double Sum(const std::vector<double> &a)
{
  return PairwiseSum(a.data(), a.size());
}

// np.average(x, weights=w) = sum(x * w) / sum(w), both pairwise.
double Average(const std::vector<double> &x, const std::vector<double> &w)
{
  std::vector<double> xw(x.size());
  for (std::size_t i = 0; i < x.size(); i++)
  {
    xw[i] = x[i] * w[i];
  }
  return Sum(xw) / Sum(w);
}

// The signed distance modulo 90 deg of each angle to c (frame.py: (th - c + 45) % 90 - 45)
// and the pieces within `window` of it.
void NearAxis(const std::vector<double> &th, const std::vector<double> &w, double c,
              double window, std::vector<double> &dd_near, std::vector<double> &w_near)
{
  dd_near.clear();
  w_near.clear();
  for (std::size_t i = 0; i < th.size(); i++)
  {
    const double dd = FlooredMod(th[i] - c + 45.0, 90.0) - 45.0;
    if (std::abs(dd) <= window)
    {
      dd_near.push_back(dd);
      w_near.push_back(w[i]);
    }
  }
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

std::optional<double> LayoutAxis(std::span<const double> ab_um)
{
  std::vector<double> th, w;
  for (std::size_t k = 0; 4 * k + 3 < ab_um.size(); k++)
  {
    const double dx = ab_um[4 * k + 2] - ab_um[4 * k],
                 dy = ab_um[4 * k + 3] - ab_um[4 * k + 1];
    const double len = std::hypot(dx, dy);
    if (len > 0.0)
    {
      th.push_back(FlooredMod(std::atan2(dy, dx) * (180.0 / std::numbers::pi), 90.0));
      w.push_back(len);
    }
  }
  if (w.empty())
  {
    return std::nullopt;
  }
  const std::int64_t nb = std::llround(90.0 / kFrameBinDeg);
  std::vector<double> h(static_cast<std::size_t>(nb), 0.0);
  for (std::size_t i = 0; i < th.size(); i++)
  {
    const auto b = std::min(static_cast<std::int64_t>(th[i] / kFrameBinDeg), nb - 1);
    h[static_cast<std::size_t>(b)] += w[i];
  }
  // A direction on a bin edge counts with its neighbour (h + roll(h, 1)); the first
  // maximum.
  std::size_t top = 0;
  double best = 0.0;
  for (std::size_t i = 0; i < h.size(); i++)
  {
    const double h2 = h[i] + h[(i + h.size() - 1) % h.size()];
    if (i == 0 || h2 > best)
    {
      best = h2;
      top = i;
    }
  }
  double c = FlooredMod(static_cast<double>(top) * kFrameBinDeg, 90.0);
  std::vector<double> dd, wn;
  NearAxis(th, w, c, kFrameRefineDeg + kFrameBinDeg, dd, wn);
  if (Sum(wn) < kFrameDominantShare * Sum(w))
  {
    return std::nullopt;
  }
  c = FlooredMod(c + Average(dd, wn), 90.0);
  // The second pass is centred on the first mean: the window turns with the input.
  NearAxis(th, w, c, kFrameRefineDeg, dd, wn);
  const double deg = dd.empty() ? c : FlooredMod(c + Average(dd, wn), 90.0);
  return deg * (std::numbers::pi / 180.0);
}

std::array<std::array<double, 4>, 8> CandidateFrames(std::optional<double> phi,
                                                     const std::array<double, 4> &chord)
{
  std::array<double, 4> base = chord;
  if (phi)
  {
    const double c = std::cos(*phi), s = std::sin(*phi);
    base = {c, s, -s, c};
  }
  if (base[0] * base[3] - base[1] * base[2] < 0.0)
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
  const std::optional<double> phi = LayoutAxis(ab_um);
  out.layout_axis = phi.has_value();
  out.phi = phi.value_or(0.0);
  const auto frames = CandidateFrames(phi, chord);
  std::array<std::vector<DescriptionRow>, 8> keys;
  for (int i = 0; i < 8; i++)
  {
    keys[i] = Description(ab_um, lab, O, frames[i], R_um);
    if (out.candidate < 0 || keys[i] < keys[out.candidate])
    {
      out.candidate = i;
    }
  }
  for (int i = 0; i < 8; i++)
  {
    out.ties += (i != out.candidate && keys[i] == keys[out.candidate]) ? 1 : 0;
  }
  out.M = frames[out.candidate];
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
