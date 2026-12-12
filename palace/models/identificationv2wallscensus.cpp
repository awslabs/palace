// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2wallscensus.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <fmt/format.h>
#include <mfem.hpp>
#include "models/identificationv2field.hpp"
#include "models/identificationv2resolution.hpp"
#include "models/identificationv2servingtotals.hpp"
#include "models/identificationv2stations.hpp"
#include "models/surfaceresponseoperator.hpp"
#include "utils/communication.hpp"

namespace palace::identv2
{

WallsCensus::WallsCensus(mfem::ParMesh &mesh, double R_um, double length_scale)
  : mesh(mesh), R_mesh(R_um * length_scale), length_scale(length_scale),
    pieces(mesh.GetComm())
{
  if (!(R_mesh > 0.0) || !std::isfinite(R_mesh))
  {
    throw std::invalid_argument("WallsCensus: a matching radius and a length scale > 0");
  }
}

ChunkConsumer WallsCensus::Placements()
{
  return [this](const WalkedChunk &chunk)
  {
    const auto &w = chunk.located;
    for (std::size_t p = 0; !chunk.last && p + 1 < w.offsets.size(); p++)
    {
      keys.emplace_back(0, chunk.placements.at(p).owner);  // its OwnerList row
      auto &x = points.emplace_back();
      for (std::size_t v = w.offsets[p]; v < w.offsets[p + 1]; v++)
      {
        x.push_back({w.points[3 * v], w.points[3 * v + 1], w.points[3 * v + 2]});
      }
    }
  };
}

SectionConsumer WallsCensus::Knots()
{
  return [this](const SectionPass &pass)
  {
    for (const StretchApplication &app : pass.applications)
    {
      if (!app.fallback.empty())
      {
        continue;  // not applied: its records are not read
      }
      const SectionStretch &s = pass.stretches.at(app.stretch);
      const auto &xy = pass.held.builds.at(s.build).stored.X;
      const int s_z = SectionStationSz(s.substrate_side);
      keys.emplace_back(1, s.owner);  // the run's index (PlanServing's unit of a section)
      auto &x = points.emplace_back();
      for (const Station &station : pass.stations.at(app.stretch).stations)
      {
        const StationFrame frame = FrameOfStation(station, s.metal_side, s_z);
        for (std::size_t k = 0; 2 * k + 1 < xy.size(); k++)
        {
          x.push_back(PlacedKnot(frame, &xy[2 * k], length_scale));
        }
      }
    }
  };
}

ChunkConsumer WallsCensus::Placements(ChunkConsumer next)
{
  return [census = Placements(), next = std::move(next)](const WalkedChunk &chunk)
  {
    census(chunk);
    if (next)
    {
      next(chunk);
    }
  };
}

SectionConsumer WallsCensus::Sections()
{
  return Sections(SectionConsumer{});
}

SectionConsumer WallsCensus::Sections(SectionConsumer next)
{
  return [this, census = Knots(), next = std::move(next)](const SectionPass &pass)
  {
    census(pass);
    if (next)
    {
      next(pass);
    }
    pieces.Record(pass);  // after `next`: a pass's finish may clear a part's sums
  };
}

std::vector<double> WallsCensus::Readings(const std::vector<ServedRecord> &records) const
{
  const auto started = std::chrono::steady_clock::now();
  std::array<long long, 2> count = {static_cast<long long>(keys.size()), 0};
  for (const auto &x : points)
  {
    count[1] += static_cast<long long>(x.size());
  }
  Mpi::GlobalSum(2, count.data(), mesh.GetComm());
  const auto located = LocateResolutionPatchKnots(mesh, 3, points);
  std::vector<double> mine;  // kind, key, h / R a piece
  for (std::size_t k = 0; k < keys.size(); k++)
  {
    const double h = (located.at(k).located > 0) ? located[k].h / R_mesh
                                                 : std::numeric_limits<double>::quiet_NaN();
    mine.insert(mine.end(), {double(keys[k].first), double(keys[k].second), h});
  }
  const auto all = Mpi::GatherLarge(mine, 0, mesh.GetComm());
  std::map<std::pair<int, std::int64_t>, double> by_key;
  std::string error;
  for (std::size_t k = 0; k + 2 < all.size(); k += 3)
  {
    const std::pair<int, std::int64_t> key = {int(all[k]), std::int64_t(all[k + 1])};
    if (!by_key.emplace(key, all[k + 2]).second && error.empty())
    {
      error =
          fmt::format("the walls census: piece {} {} read twice", key.first, key.second);
    }
  }
  StopOnAnyRank(mesh.GetComm(), error);
  PrintServingStage(mesh.GetComm(),
                    fmt::format("the walls census ({} pieces, {} points located once)",
                                count[0], count[1]),
                    started);
  std::vector<double> out;
  for (const ServedRecord &r : records)
  {
    const auto it =
        by_key.find((r.run >= 0) ? std::pair<int, std::int64_t>{1, r.run}
                                 : std::pair<int, std::int64_t>{0, r.record.row});
    out.push_back((it != by_key.end()) ? it->second
                                       : std::numeric_limits<double>::quiet_NaN());
  }
  return out;
}

std::array<double, kServedTypes> WallsM90(const std::vector<ServedRecord> &records,
                                          std::span<const double> readings,
                                          std::int32_t field)
{
  if (readings.size() != records.size())
  {
    throw std::invalid_argument("WallsM90: one h / R a record");
  }
  std::array<double, kServedTypes> out;
  out.fill(std::numeric_limits<double>::quiet_NaN());
  for (std::size_t t = 0; t < kServedTypes; t++)
  {
    std::vector<std::pair<double, double>> pieces;  // h / R, weight
    bool unread = false;
    for (std::size_t k = 0; k < records.size(); k++)
    {
      const double w = records[k].record.served[t];
      if (records[k].record.field.field != field || !(w > 0.0))
      {
        continue;
      }
      unread = unread || !std::isfinite(readings[k]);
      pieces.emplace_back(readings[k], w);
    }
    if (unread || pieces.empty())
    {
      continue;  // WALLS-NOT-READ
    }
    std::sort(pieces.begin(), pieces.end());
    double whole = 0.0, sum = 0.0;
    for (const auto &piece : pieces)
    {
      whole += piece.second;
    }
    for (const auto &[h, w] : pieces)
    {
      sum += w;
      if (sum >= kWallsQuantile * whole)
      {
        out[t] = h;
        break;
      }
    }
  }
  return out;
}

double RowWallsM90(int interface, std::span<const owners::TargetEntry> entries,
                   const std::array<double, kServedTypes> &m90)
{
  for (const owners::TargetEntry &e : entries)
  {
    if (e.index == interface)
    {
      return m90.at(ServedTypeOf(e.type));
    }
  }
  return std::numeric_limits<double>::quiet_NaN();
}

void SetRowResolutionRecords(std::span<SurfaceParticipationRow> rows,
                             const std::string &route_digest,
                             const std::shared_ptr<const ServedSetRecord> &served_set,
                             const std::array<double, kServedTypes> &m90,
                             std::span<const owners::TargetEntry> entries,
                             const std::map<int, double> &ports)
{
  for (SurfaceParticipationRow &row : rows)
  {
    row.route_digest = route_digest;
    row.served_digest = served_set ? served_set->digest : std::string();
    row.served_set = served_set;
    row.m90 = RowWallsM90(row.interface, entries, m90);  // the walls' h / R
    row.mode_ports = ports;
  }
}

}  // namespace palace::identv2
