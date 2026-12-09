// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2contactruns.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <fmt/format.h>
#include "models/identificationv2maxwell.hpp"
#include "models/identificationv2problems.hpp"

namespace palace::identv2
{

namespace
{

// A knot on a side x = +-a of a section's wall: within 1e-6 um of it (a 3D wall's SHEET
// contact's distance to its sheet plane, the same round-off scale of the stored knots).
constexpr double kSideUm = 1.0e-6;

// Half a pm (um): an SMP's ends are rounded to 1 pm, so an interval end at the section's
// side (+-a) is the side itself (SectionGroupFramePoints' rule).
constexpr double kSmpEndUm = 5.0e-7;

[[noreturn]] void Defect(const std::string &what)
{
  throw std::logic_error("CONTACT-RUN: " + what);
}

}  // namespace

bool ContactReadable(double length_um, double t_um)
{
  return length_um > 2.0 * t_um;
}

std::vector<ContactRun> SectionContactRuns(std::span<const double> xy,
                                           std::span<const int> group,
                                           const SectionProblem &p,
                                           std::span<const std::vector<int>> smp_groups,
                                           double t_um)
{
  const std::size_t n = group.size();
  if (xy.size() != 2 * n)
  {
    throw std::invalid_argument("SectionContactRuns: two coordinates a knot");
  }
  std::vector<ContactRun> out;
  // A run's first knot: a contact whose predecessor on the closed wall is of another group.
  std::size_t start = n;
  for (std::size_t i = 0; i < n && start == n; i++)
  {
    start = (group[i] >= 0 && group[(i + n - 1) % n] != group[i]) ? i : n;
  }
  if (start == n)
  {
    if (std::any_of(group.begin(), group.end(), [](int g) { return g >= 0; }))
    {
      Defect("the whole wall is one contact of one group");
    }
    return out;
  }
  for (std::size_t s = 0; s < n; s++)
  {
    const std::size_t i = (start + s) % n, prev = (i + n - 1) % n;
    if (group[i] >= 0 && (s == 0 || group[prev] != group[i]))
    {
      out.push_back({group[i], {}, 0.0, false});
    }
    if (group[i] >= 0)
    {
      out.back().knots.push_back(static_cast<int>(i));
    }
  }
  std::sort(out.begin(), out.end(), [](const ContactRun &x, const ContactRun &y)
            { return x.knots.front() < y.knots.front(); });
  for (auto &run : out)
  {
    int side = 0;
    double y = 0.0;
    for (const int k : run.knots)
    {
      const double x = xy[2 * k];
      const int at = (std::abs(x - p.a) <= kSideUm)   ? 1
                     : (std::abs(x + p.a) <= kSideUm) ? -1
                                                      : 0;
      side = (k == run.knots.front() || at == side) ? at : 0;
      y += xy[2 * k + 1] / static_cast<double>(run.knots.size());
      if (side == 0)
      {
        Defect(fmt::format("the run of group {} at knot {} lies on no side x = +-a",
                           run.group, run.knots.front()));
      }
    }
    const int sheet = (p.facing && std::abs(y - p.g) < std::abs(y)) ? 1 : 0;
    if (static_cast<std::size_t>(run.group) >= smp_groups.size())
    {
      Defect(fmt::format("group {} has no SMP groups", run.group));
    }
    const auto &ids = smp_groups[static_cast<std::size_t>(run.group)];
    int found = 0;
    for (std::size_t i = 0; i < p.x0[sheet].size(); i++)
    {
      const bool reaches = IntervalReachesSide(p, sheet, i, side);
      if (reaches && std::find(ids.begin(), ids.end(), p.group[sheet][i]) != ids.end())
      {
        run.length = p.x1[sheet][i] - p.x0[sheet][i];
        found++;
      }
    }
    if (found != 1)
    {
      Defect(fmt::format("the run of group {} at knot {} meets {} intervals of its sheet "
                         "reaching its side",
                         run.group, run.knots.front(), found));
    }
    run.readable = ContactReadable(run.length, t_um);
    run.sheet = sheet, run.side = side;  // its place (WR-R54)
    // WM-R14 Q2: read on its own sheet's plane alone (the device's metal), never over the
    // stored film's thickness.
    const double plane = (sheet == 1) ? p.g : 0.0;
    for (const int k : run.knots)
    {
      if (std::abs(xy[2 * k + 1] - plane) <= kSideUm)
      {
        run.reading.push_back(k);
      }
    }
    if (run.reading.empty())
    {
      Defect(fmt::format("the run of group {} at knot {} has no knot on its sheet's plane",
                         run.group, run.knots.front()));
    }
  }
  return out;
}

std::vector<ContactRun> WallContactRuns(std::span<const double> X,
                                        std::span<const int> cells,
                                        std::span<const int> group,
                                        std::span<const std::uint8_t> sheet, double t_um)
{
  const std::size_t n = group.size();
  if (X.size() != 3 * n || sheet.size() != n || cells.size() % 3 != 0)
  {
    throw std::invalid_argument("WallContactRuns: the sizes of the wall do not agree");
  }
  const auto on = [&](int v) { return sheet[v] == kWallVertexSheet && group[v] >= 0; };
  std::vector<std::pair<int, int>> edges;
  for (std::size_t c = 0; c < cells.size(); c += 3)
  {
    for (std::size_t e = 0; e < 3; e++)
    {
      const int a = std::min(cells[c + e], cells[c + (e + 1) % 3]),
                b = std::max(cells[c + e], cells[c + (e + 1) % 3]);
      if (a < 0 || static_cast<std::size_t>(b) >= n)
      {
        throw std::invalid_argument("WallContactRuns: a triangle's vertex out of range");
      }
      if (on(a) && on(b) && group[a] == group[b])
      {
        edges.emplace_back(a, b);
      }
    }
  }
  std::sort(edges.begin(), edges.end());
  edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
  std::vector<int> root(n);
  std::iota(root.begin(), root.end(), 0);
  const auto find = [&](int v)
  {
    while (root[v] != v)
    {
      v = root[v] = root[root[v]];
    }
    return v;
  };
  for (const auto &[a, b] : edges)
  {
    const int ra = find(a), rb = find(b);
    root[std::max(ra, rb)] = std::min(ra, rb);  // a piece's root: its lowest vertex
  }
  std::map<int, std::size_t> piece;  // root -> its run
  std::vector<ContactRun> out;
  for (std::size_t v = 0; v < n; v++)
  {
    if (on(static_cast<int>(v)))
    {
      const auto [it, added] = piece.emplace(find(static_cast<int>(v)), out.size());
      if (added)
      {
        out.push_back({group[v], {}, 0.0, false});
      }
      out[it->second].knots.push_back(static_cast<int>(v));
    }
  }
  for (const auto &[a, b] : edges)
  {
    out[piece.at(find(a))].length += std::hypot(
        X[3 * a] - X[3 * b], X[3 * a + 1] - X[3 * b + 1], X[3 * a + 2] - X[3 * b + 2]);
  }
  for (auto &run : out)
  {
    run.readable = ContactReadable(run.length, t_um);
    run.reading = run.knots;  // SHEET contacts lie on a sheet plane
  }
  std::stable_sort(out.begin(), out.end(), [](const ContactRun &x, const ContactRun &y)
                   { return x.group < y.group; });
  return out;
}

std::vector<double> ReadableGroupPotentials(std::span<const ContactRun> runs,
                                            std::span<const double> phi, int groups)
{
  std::vector<double> sum(static_cast<std::size_t>(std::max(groups, 0)), 0.0), count(sum);
  for (const auto &run : runs)
  {
    if (run.readable && run.group >= 0 && run.group < groups && !run.reading.empty())
    {
      double mean = 0.0;
      for (const int k : run.reading)
      {
        mean += phi[k] / static_cast<double>(run.reading.size());
      }
      sum[run.group] += mean;
      count[run.group] += 1.0;
    }
  }
  for (std::size_t k = 0; k < sum.size(); k++)
  {
    sum[k] =
        (count[k] > 0.0) ? sum[k] / count[k] : std::numeric_limits<double>::quiet_NaN();
  }
  return sum;
}

double ContactRunDeparture(std::span<const ContactRun> runs,
                           std::span<const std::vector<double>> phi,
                           std::span<const std::vector<double>> V, double scale)
{
  if (!(scale > 0.0) || phi.size() != V.size())
  {
    return 0.0;
  }
  double largest = 0.0;
  for (const auto &run : runs)
  {
    if (!run.readable || run.reading.empty())
    {
      continue;
    }
    double square = 0.0;
    const auto g = static_cast<std::size_t>(run.group);
    for (std::size_t part = 0; part < phi.size(); part++)
    {
      double mean = 0.0;
      for (const int k : run.reading)
      {
        mean += phi[part].at(static_cast<std::size_t>(k)) /
                static_cast<double>(run.reading.size());
      }
      square += (mean - V[part].at(g)) * (mean - V[part].at(g));
    }
    largest = std::max(largest, std::sqrt(square));
  }
  return largest / scale;
}

std::vector<std::uint8_t> SliverMask(std::span<const ContactRun> runs, std::size_t n)
{
  std::vector<std::uint8_t> mask(n, 0);
  for (const auto &run : runs)
  {
    for (const int k : run.knots)
    {
      mask.at(static_cast<std::size_t>(k)) =
          run.readable ? mask[static_cast<std::size_t>(k)] : 1;
    }
  }
  return mask;
}

std::vector<std::uint8_t> ContactReadMask(std::span<const ContactRun> runs, std::size_t n,
                                          std::span<const int> unread)
{
  std::vector<std::uint8_t> mask = SliverMask(runs, n);
  for (const int v : unread)
  {
    mask.at(static_cast<std::size_t>(v)) = 1;
  }
  return mask;
}

std::vector<ContactRun> RunsReadAt(std::span<const ContactRun> runs,
                                   std::span<const int> unread)
{
  std::vector<ContactRun> out(runs.begin(), runs.end());
  for (auto &run : out)
  {
    std::erase_if(run.reading, [&](int k)
                  { return std::binary_search(unread.begin(), unread.end(), k); });
  }
  return out;
}

bool IntervalReachesSide(const SectionProblem &p, int sheet, std::size_t i, int side)
{
  const auto j = static_cast<std::size_t>(sheet);
  return (side > 0) ? std::abs(p.x1[j].at(i) - p.a) <= kSmpEndUm
                    : std::abs(p.x0[j].at(i) + p.a) <= kSmpEndUm;
}

int ContactPlaceBit(int sheet, int side)
{
  return 2 * sheet + ((side > 0) ? 1 : 0);
}

std::uint8_t SectionUnreadPlaces(const SectionProblem &device, const SectionProblem &stored)
{
  const auto holds = [](const SectionProblem &p, int j, int side)
  {
    const bool sheet = (j == 0) || p.facing;
    for (std::size_t i = 0; sheet && i < p.x0[static_cast<std::size_t>(j)].size(); i++)
    {
      if (IntervalReachesSide(p, j, i, side))
      {
        return true;
      }
    }
    return false;
  };
  std::uint8_t places = 0;
  for (int j = 0; j < 2; j++)
  {
    for (const int side : {-1, 1})
    {
      if (holds(stored, j, side) && !holds(device, j, side))
      {
        places |= static_cast<std::uint8_t>(1u << ContactPlaceBit(j, side));
      }
    }
  }
  return places;
}

}  // namespace palace::identv2
