// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2maxwellsections.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <mfem.hpp>
#include "models/identificationv2maxwellserving.hpp"
#include "utils/communication.hpp"

namespace palace::identv2
{

namespace
{

// The integral of a piece's interpolant of g over [a, b] (inside its [t0, t1]): mfem's
// Gauss rule on the segment, exact to the interpolant's degree.
double PieceIntegral(const PieceValues &p, double a, double b)
{
  const int degree = std::max(static_cast<int>(p.values.size()) - 1, 1);
  const auto &rule = mfem::IntRules.Get(mfem::Geometry::SEGMENT, degree);
  double sum = 0.0;
  for (int q = 0; q < rule.GetNPoints(); q++)
  {
    const auto &ip = rule.IntPoint(q);
    sum += ip.weight * InterpolatePiece(p.values, p.t0, p.t1, a + ip.x * (b - a));
  }
  return sum * (b - a);
}

}  // namespace

SectionWallPotentials MaxwellWallPotentials(std::span<const WallSubSegment> subs,
                                            std::span<const double> lengths,
                                            std::span<const int> group,
                                            std::vector<std::vector<PieceValues>> &wall)
{
  const std::size_t U = subs.size(), n = group.size();
  if (lengths.size() != U || wall.size() != U)
  {
    throw std::invalid_argument("MaxwellWallPotentials: one length and one piece list a "
                                "sub-segment");
  }
  SectionWallPotentials out;
  out.knot.assign(n, std::numeric_limits<double>::quiet_NaN());
  std::size_t start = U;
  for (std::size_t u = 0; u < U && start == U; u++)
  {
    start = (group[subs[u].first] >= 0) ? u : U;
  }
  if (start == U)
  {
    return out;
  }
  out.anchored = true;
  // Once around from the start: per sub-segment its arc and phi at t = 0, per piece phi at
  // its t0; the misclosure phi at the end.
  std::vector<double> arc(U, 0.0), at_start(U, 0.0);
  std::vector<std::vector<double>> before(U);
  double phi = 0.0, L = 0.0;
  for (std::size_t step = 0; step < U; step++)
  {
    const std::size_t u = (start + step) % U;
    arc[u] = L;
    at_start[u] = phi;
    L += lengths[u];
    for (const auto &p : wall[u])
    {
      before[u].push_back(phi);
      phi -= PieceIntegral(p, p.t0, p.t1);
    }
  }
  out.misclosure = phi;
  const auto spread = [&](std::size_t u, double t)
  { return out.misclosure * (arc[u] + t * lengths[u]) / L; };
  // The contact knots (a sub-segment's last knot is the next one's first): phi from the
  // piece holding the knot, else the value after the pieces before it (a gap adds nothing).
  for (std::size_t u = 0; u < U; u++)
  {
    const auto &sub = subs[u];
    for (std::size_t l = 0; l < sub.segments; l++)
    {
      const std::size_t i = (sub.first + l) % n;
      if (group[i] < 0)
      {
        continue;
      }
      const double t = sub.t[l];
      double v = at_start[u];
      for (std::size_t q = 0; q < wall[u].size() && t >= wall[u][q].t0; q++)
      {
        const auto &p = wall[u][q];
        v = before[u][q] - PieceIntegral(p, p.t0, std::min(t, p.t1));
        if (t <= p.t1)
        {
          break;
        }
      }
      out.knot[i] = v - spread(u, t);
    }
  }
  // The pieces' values made phi at their parameters.
  for (std::size_t u = 0; u < U; u++)
  {
    for (std::size_t q = 0; q < wall[u].size(); q++)
    {
      auto &p = wall[u][q];
      const auto t = PieceParameters(p.t0, p.t1, static_cast<int>(p.values.size()) - 1);
      std::vector<double> v(t.size());
      for (std::size_t j = 0; j < t.size(); j++)
      {
        v[j] = before[u][q] - PieceIntegral(p, p.t0, t[j]) - spread(u, t[j]);
      }
      p.values = std::move(v);
    }
  }
  return out;
}

namespace
{

// One station's read of one part (the integrand's station member): the group potentials,
// the departures and spreads into `groups` and `rd`; CONDUCTORS where it cannot be served.
void ReadStationPart(const SectionWallPotentials &w, std::span<const int> group,
                     std::size_t part, GroupPotentials &groups, MaxwellStationRead &rd)
{
  const std::size_t G = groups.potential.size();
  std::vector<double> count(G, 0.0);
  bool finite = w.anchored;
  for (std::size_t i = 0; i < group.size(); i++)
  {
    if (group[i] >= 0)
    {
      groups.potential.at(static_cast<std::size_t>(group[i])) += w.knot[i];
      count[static_cast<std::size_t>(group[i])] += 1.0;
    }
  }
  for (std::size_t k = 0; k < G; k++)
  {
    groups.potential[k] /= count[k];  // no contact knot: 0 / 0, not finite
    finite = finite && std::isfinite(groups.potential[k]);
  }
  auto &dep = rd.departure[part];
  dep.clear();
  for (std::size_t i = 0; i < group.size(); i++)
  {
    if (group[i] >= 0)
    {
      const std::size_t k = static_cast<std::size_t>(group[i]);
      dep.push_back(w.knot[i] - groups.potential[k]);
      finite = finite && std::isfinite(dep.back());
      groups.spread[k] = std::max(groups.spread[k], std::abs(dep.back()));
    }
  }
  groups.conductors = !finite;
  rd.anchored = rd.anchored && w.anchored;
  rd.potential[part] = groups.potential;
  rd.spread[part] = groups.spread;
  rd.misclosure[part] = w.misclosure;
  if (part == 1 && finite)
  {
    if (rd.departure[0].size() != dep.size() || rd.potential[0].size() != G)
    {
      throw std::logic_error("a Maxwell station's parts read different walls");
    }
    for (std::size_t c = 0; c < dep.size(); c++)
    {
      rd.reading = std::max(rd.reading, std::hypot(rd.departure[0][c], dep[c]));
    }
    for (std::size_t k = 1; k < G; k++)
    {
      rd.amplitude =
          std::max(rd.amplitude, std::hypot(rd.potential[0][k] - rd.potential[0][0],
                                            groups.potential[k] - groups.potential[0]));
    }
  }
}

}  // namespace

SectionIntegrand MaxwellSectionIntegrand(MaxwellSectionState &state)
{
  SectionIntegrand out;
  out.piece = [](const mfem::ParGridFunction *field, int cell,
                 std::span<const mfem::IntegrationPoint> ip,
                 const std::array<double, 3> &p0, const std::array<double, 3> &p1,
                 std::span<double> values)
  {
    mfem::Vector E(3);
    for (std::size_t q = 0; q < ip.size(); q++)
    {
      values[q] = 0.0;
      if (field)
      {
        field->GetVectorValue(cell, ip[q], E);
        for (int d = 0; d < 3; d++)
        {
          values[q] += E(d) * (p1[d] - p0[d]);
        }
      }
    }
  };
  out.station =
      [&state](std::size_t app, std::size_t j, std::size_t field, const StoredBuild &build,
               std::span<const WallSubSegment> subs, std::span<const double> lengths,
               std::vector<std::vector<PieceValues>> &wall, GroupPotentials &groups)
  {
    auto &reads = state.reads;
    reads.resize(std::max(reads.size(), app + 1));
    reads[app].resize(std::max(reads[app].size(), j + 1));
    reads[app][j].resize(std::max(reads[app][j].size(), field / 2 + 1));
    const std::size_t G = static_cast<std::size_t>(std::max(build.stored.groups, 0));
    groups.potential.assign(G, 0.0);
    groups.spread.assign(G, 0.0);
    try
    {
      const auto w = MaxwellWallPotentials(subs, lengths, build.stored.group, wall);
      ReadStationPart(w, build.stored.group, field % 2, groups, reads[app][j][field / 2]);
    }
    catch (const std::exception &e)
    {
      state.defect += std::string(e.what()) + "\n";
      groups.conductors = true;
    }
  };
  return out;
}

std::vector<MaxwellSectionScale>
FinishMaxwellSections(const MaxwellSectionState &state,
                      std::vector<StretchApplication> &apps,
                      const std::vector<StretchStations> &stations,
                      const MaxwellServingState *three_d, std::size_t fields, MPI_Comm comm)
{
  StopOnAnyRank(comm, state.defect);
  // Per applied run the stations entering its sums: not clipped, and no clipped station in
  // their sub-interval (ruling WR-R9).
  const auto entering = [&](std::size_t ai)
  {
    const auto &app = apps[ai];
    const auto &st = stations.at(app.stretch).stations;
    std::vector<char> left_out, in(st.size(), 0);
    for (std::size_t j = 0; j < st.size() && j < app.stations.size(); j++)
    {
      left_out.resize(std::max(left_out.size(), st[j].interval + 1), 0);
      left_out[st[j].interval] |= app.stations[j].clipped ? 1 : 0;
    }
    for (std::size_t j = 0; j < st.size() && j < app.stations.size(); j++)
    {
      in[j] = (left_out[st[j].interval] == 0 && j < state.reads[ai].size()) ? 1 : 0;
    }
    return in;
  };
  const std::size_t A = std::min(apps.size(), state.reads.size());
  std::vector<double> amax(fields, 0.0);
  for (std::size_t ai = 0; ai < A; ai++)
  {
    const auto in = entering(ai);
    for (std::size_t j = 0; j < in.size(); j++)
    {
      for (std::size_t f = 0; in[j] && f < fields && f < state.reads[ai][j].size(); f++)
      {
        amax[f] = std::max(amax[f], state.reads[ai][j][f].amplitude);
      }
    }
  }
  Mpi::GlobalMax(static_cast<int>(fields), amax.data(), comm);
  std::vector<MaxwellSectionScale> out(fields);
  for (std::size_t f = 0; f < fields; f++)
  {
    out[f].sections = amax[f];
    out[f].scale =
        std::max(amax[f], (three_d && f < three_d->amax.size()) ? three_d->amax[f] : 0.0);
  }
  for (std::size_t ai = 0; ai < A; ai++)
  {
    auto &app = apps[ai];
    if (!app.fallback.empty() || app.groups.size() < 2 * fields)
    {
      continue;
    }
    const auto in = entering(ai);
    for (std::size_t f = 0; f < fields; f++)
    {
      double reading = 0.0;
      std::array<std::vector<double>, 2> spread;
      for (std::size_t part = 0; part < 2; part++)
      {
        spread[part].assign(app.groups[2 * f + part].potential.size(), 0.0);
      }
      for (std::size_t j = 0; j < in.size(); j++)
      {
        if (!in[j] || f >= state.reads[ai][j].size())
        {
          continue;
        }
        const auto &rd = state.reads[ai][j][f];
        reading = std::max(reading, rd.reading);
        for (std::size_t part = 0; part < 2; part++)
        {
          for (std::size_t k = 0; k < spread[part].size() && k < rd.spread[part].size();
               k++)
          {
            spread[part][k] = std::max(spread[part][k], rd.spread[part][k]);
          }
        }
      }
      const bool conductors =
          app.groups[2 * f].conductors || app.groups[2 * f + 1].conductors ||
          (out[f].scale > 0.0 && reading / out[f].scale > kMaxwellReadingBar);
      for (std::size_t part = 0; part < 2; part++)
      {
        auto &g = app.groups[2 * f + part];
        g.spread = spread[part];
        g.conductors = conductors;
        if (conductors)
        {
          app.sums.at(2 * f + part) = {};
        }
      }
    }
  }
  // THE COUNT OF WM-R6 (information): the 3D reads CONDUCTORS by their own A_max whose
  // reading against the scale is within the bar.
  std::vector<double> stricter(fields, 0.0);
  for (std::size_t r = 0; three_d && r < three_d->reads.size(); r++)
  {
    const auto &read = three_d->reads[r];
    for (std::size_t f = 0; f < fields && f < read.fields.size(); f++)
    {
      const auto &x = read.fields[f].read;
      if (x.has_reading && x.ratio > kMaxwellReadingBar && out[f].scale > 0.0 &&
          x.reading / out[f].scale <= kMaxwellReadingBar)
      {
        stricter[f] += 1.0;
      }
    }
  }
  Mpi::GlobalSum(static_cast<int>(fields), stricter.data(), comm);
  for (std::size_t f = 0; f < fields; f++)
  {
    out[f].stricter = stricter[f];
  }
  return out;
}

}  // namespace palace::identv2
