// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2stations.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace palace::identv2
{

namespace
{

// P_n(z) and P_n'(z) by the three-term recurrence.
void Legendre(int n, double z, double &p, double &dp)
{
  double p0 = 1.0, p1 = z;
  for (int k = 2; k <= n; k++)
  {
    const double p2 = ((2.0 * k - 1.0) * z * p1 - (k - 1.0) * p0) / k;
    p0 = p1;
    p1 = p2;
  }
  p = (n == 0) ? 1.0 : p1;
  dp = (n == 0) ? 0.0 : n * (z * p1 - p0) / (z * z - 1.0);
}

std::array<double, 3> Difference(std::span<const double> x, std::size_t a, std::size_t b)
{
  return {x[3 * b] - x[3 * a], x[3 * b + 1] - x[3 * a + 1], x[3 * b + 2] - x[3 * a + 2]};
}

double Dot(const std::array<double, 3> &a, const std::array<double, 3> &b)
{
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

}  // namespace

GaussLegendreRule GaussLegendre(int n)
{
  if (n < 1)
  {
    throw std::invalid_argument("GaussLegendre: n must be at least 1");
  }
  constexpr double pi = 3.14159265358979323846;
  GaussLegendreRule r;
  r.x.assign(n, 0.0);
  r.w.assign(n, 0.0);
  for (int i = 0; i < (n + 1) / 2; i++)
  {
    const bool middle = (n % 2 == 1) && (2 * i + 1 == n);
    double z = middle ? 0.0 : std::cos(pi * (i + 0.75) / (n + 0.5)), p = 0.0, dp = 0.0;
    for (int it = 0; it < 100 && !middle; it++)
    {
      Legendre(n, z, p, dp);
      const double dz = p / dp;
      z -= dz;
      if (std::abs(dz) <= 4.0 * std::numeric_limits<double>::epsilon())
      {
        break;
      }
    }
    Legendre(n, z, p, dp);
    const double w = 2.0 / ((1.0 - z * z) * dp * dp);
    r.x[i] = -z;
    r.x[n - 1 - i] = z;
    r.w[i] = w;
    r.w[n - 1 - i] = w;
  }
  return r;
}

std::vector<double> PolylineArclengths(std::span<const double> polyline)
{
  const std::size_t n = polyline.size() / 3;
  std::vector<double> s(n, 0.0);
  for (std::size_t k = 1; k < n; k++)
  {
    const auto d = Difference(polyline, k - 1, k);
    s[k] = s[k - 1] + std::sqrt(Dot(d, d));
  }
  return s;
}

std::optional<double> ArclengthOnPolyline(std::span<const double> polyline,
                                          std::span<const double> arclengths,
                                          const std::array<double, 3> &point,
                                          double tolerance)
{
  const std::size_t n = polyline.size() / 3;
  double best = std::numeric_limits<double>::infinity(), xi = 0.0;
  for (std::size_t k = 0; k + 1 < n; k++)
  {
    const auto d = Difference(polyline, k, k + 1);
    const double d2 = Dot(d, d);
    if (d2 == 0.0)
    {
      continue;
    }
    const std::array<double, 3> v = {point[0] - polyline[3 * k],
                                     point[1] - polyline[3 * k + 1],
                                     point[2] - polyline[3 * k + 2]};
    const double u = std::clamp(Dot(v, d) / d2, 0.0, 1.0);
    const std::array<double, 3> e = {v[0] - u * d[0], v[1] - u * d[1], v[2] - u * d[2]};
    const double dist = std::sqrt(Dot(e, e));
    if (dist < best)
    {
      best = dist;
      xi = arclengths[k] + u * (arclengths[k + 1] - arclengths[k]);
    }
  }
  if (!(best <= tolerance))
  {
    return std::nullopt;
  }
  return xi;
}

std::vector<double> StationBreakpoints(std::span<const double> arclengths, double xi0,
                                       double xi1, std::vector<double> mesh_xi,
                                       double tolerance)
{
  if (!(xi0 < xi1))
  {
    throw std::invalid_argument("StationBreakpoints: the span needs xi0 < xi1");
  }
  std::vector<double> anchors = {xi0};
  for (const double s : arclengths)
  {
    if (s > xi0 && s < xi1)
    {
      anchors.push_back(s);
    }
  }
  anchors.push_back(xi1);
  std::sort(mesh_xi.begin(), mesh_xi.end());
  std::vector<double> out = anchors;
  double last = -std::numeric_limits<double>::infinity();
  for (const double m : mesh_xi)
  {
    if (!(m > xi0 + tolerance && m < xi1 - tolerance) || m - last <= tolerance)
    {
      continue;
    }
    const auto at = std::lower_bound(anchors.begin(), anchors.end(), m);
    const bool near_anchor = (at != anchors.end() && *at - m <= tolerance) ||
                             (at != anchors.begin() && m - *(at - 1) <= tolerance);
    if (!near_anchor)
    {
      out.push_back(m);
      last = m;
    }
  }
  std::sort(out.begin(), out.end());
  return out;
}

std::vector<Station> MakeStations(std::span<const double> polyline,
                                  std::span<const double> arclengths,
                                  std::span<const double> breakpoints, int order)
{
  if (order < 1 || arclengths.size() < 2 || polyline.size() != 3 * arclengths.size())
  {
    throw std::invalid_argument("MakeStations: order >= 1 and a polyline of two points");
  }
  const std::array<GaussLegendreRule, 2> rules = {GaussLegendre(order + 1),
                                                  GaussLegendre(order + 2)};
  const std::size_t segments = arclengths.size() - 1;
  std::vector<Station> out;
  for (std::size_t i = 0; i + 1 < breakpoints.size(); i++)
  {
    const double mid = 0.5 * (breakpoints[i] + breakpoints[i + 1]),
                 half = 0.5 * (breakpoints[i + 1] - breakpoints[i]);
    const auto up = std::upper_bound(arclengths.begin(), arclengths.end(), mid);
    const std::size_t k = std::min<std::size_t>(
        segments - 1, static_cast<std::size_t>(
                          std::max<std::ptrdiff_t>(0, (up - arclengths.begin()) - 1)));
    const auto d = Difference(polyline, k, k + 1);
    const double length = std::sqrt(Dot(d, d));
    const std::array<double, 3> t = {d[0] / length, d[1] / length, d[2] / length};
    for (int set = 0; set < 2; set++)
    {
      const auto &rule = rules[set];
      for (std::size_t g = 0; g < rule.x.size(); g++)
      {
        Station st;
        st.set = set;
        st.interval = i;
        st.gauss = static_cast<int>(g);
        st.xi = mid + half * rule.x[g];
        st.weight = half * rule.w[g];
        const double u = st.xi - arclengths[k];
        for (int c = 0; c < 3; c++)
        {
          st.point[c] = polyline[3 * k + c] + u * t[c];
        }
        st.tangent = t;
        out.push_back(st);
      }
    }
  }
  return out;
}

StationFrame FrameOfStation(const Station &station, int metal_side, int s_z)
{
  const auto &t = station.tangent;
  const double c = std::sqrt(t[0] * t[0] + t[1] * t[1]);
  if (!(c > 0.0) || (metal_side != 1 && metal_side != -1) || (s_z != 1 && s_z != -1))
  {
    throw std::invalid_argument("FrameOfStation: a tangent in plan, sides of +1 or -1");
  }
  StationFrame f;
  f.origin = station.point;
  f.normal = {-metal_side * t[1] / c, metal_side * t[0] / c, 0.0};
  f.up = {0.0, 0.0, static_cast<double>(s_z)};
  return f;
}

std::array<double, 3> PlacedKnot(const StationFrame &frame, const double *xy,
                                 double length_scale)
{
  std::array<double, 3> x;
  for (int c = 0; c < 3; c++)
  {
    x[c] = (frame.origin[c] + xy[0] * frame.normal[c] + xy[1] * frame.up[c]) * length_scale;
  }
  return x;
}

std::vector<WallSubSegment> WallSubSegments(std::span<const double> xy,
                                            std::span<const int> group)
{
  const std::size_t n = xy.size() / 2;
  if (n < 3 || group.size() != n)
  {
    throw std::invalid_argument("WallSubSegments: three knots or more, a group each");
  }
  const auto dir = [&](std::size_t k) -> std::array<double, 2>
  {
    const std::size_t j = (k + 1) % n;
    return {xy[2 * j] - xy[2 * k], xy[2 * j + 1] - xy[2 * k + 1]};
  };
  std::vector<std::size_t> breaks;
  for (std::size_t k = 0; k < n; k++)
  {
    const auto a = dir((k + n - 1) % n), b = dir(k);
    const double la = std::hypot(a[0], a[1]), lb = std::hypot(b[0], b[1]);
    if (!(la > 0.0) || !(lb > 0.0))
    {
      throw std::invalid_argument("WallSubSegments: a wall segment of zero length");
    }
    const bool turn = std::abs(a[0] * b[1] - a[1] * b[0]) > kWallTurnBar * la * lb ||
                      a[0] * b[0] + a[1] * b[1] <= 0.0;
    const int g = group[k];
    const bool contact = g >= 0 && (group[(k + n - 1) % n] != g || group[(k + 1) % n] != g);
    if (turn || contact)
    {
      breaks.push_back(k);
    }
  }
  if (breaks.empty())
  {
    throw std::invalid_argument("WallSubSegments: a wall with no break");
  }
  std::vector<WallSubSegment> out;
  for (std::size_t i = 0; i < breaks.size(); i++)
  {
    WallSubSegment s;
    s.first = breaks[i];
    const std::size_t next = breaks[(i + 1) % breaks.size()];
    s.segments = (next + n - s.first) % n;
    s.segments = (s.segments == 0) ? n : s.segments;
    const std::size_t last = (s.first + s.segments) % n;
    const double ax = xy[2 * s.first], ay = xy[2 * s.first + 1];
    const double dx = xy[2 * last] - ax, dy = xy[2 * last + 1] - ay;
    const double d2 = dx * dx + dy * dy, length = std::sqrt(d2);
    for (std::size_t j = 0; j <= s.segments; j++)
    {
      const std::size_t k = (s.first + j) % n;
      s.t.push_back((j == 0) ? 0.0
                    : (j == s.segments)
                        ? 1.0
                        : ((xy[2 * k] - ax) * dx + (xy[2 * k + 1] - ay) * dy) / d2);
    }
    s.inward = {-dy / length, dx / length};
    out.push_back(std::move(s));
  }
  return out;
}

std::array<std::array<double, 3>, 2> SubSegmentSeeds(const std::array<double, 3> &p0,
                                                     const std::array<double, 3> &p1,
                                                     const std::array<double, 3> &inward,
                                                     double tau)
{
  std::array<double, 3> d = {p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]};
  const double length = std::sqrt(Dot(d, d));
  std::array<std::array<double, 3>, 2> seeds;
  for (int c = 0; c < 3; c++)
  {
    d[c] /= length;
    seeds[0][c] = p0[c] + 2.0 * tau * (d[c] + inward[c]);
    seeds[1][c] = p1[c] + 2.0 * tau * (-d[c] + inward[c]);
  }
  return seeds;
}

}  // namespace palace::identv2
