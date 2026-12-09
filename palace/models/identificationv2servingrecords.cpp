// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// The serving's records and the sections' group points (lane idv2-wire, W3c; declared in
// identificationv2servingenergies.hpp).

#include <algorithm>
#include <cmath>
#include <cstring>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>
#include <fmt/format.h>
#include "models/identificationv2library.hpp"
#include "models/identificationv2servingenergies.hpp"
#include "utils/communication.hpp"

namespace palace::identv2
{

namespace
{

// Half a pm (um): an SMP's ends are rounded to 1 pm, so an interval end at the section's
// edge (+-a) is the edge itself.
constexpr double kSmpEdgeUm = 5.0e-7;

}  // namespace

std::optional<std::vector<std::array<double, 2>>>
SectionGroupFramePoints(const SectionProblem &p,
                        std::span<const std::vector<int>> smp_groups, double t_um)
{
  std::vector<std::array<double, 2>> points(smp_groups.size());
  for (std::size_t k = 0; k < smp_groups.size(); k++)
  {
    const std::vector<int> &ids = smp_groups[k];  // wall group k's SMP group ids
    int sheet = -1;
    std::size_t at = 0;
    double widest = -1.0;
    for (int j = 0; j < 2; j++)  // the own sheet first; each sheet's intervals by x0
    {
      for (std::size_t i = 0; (j == 0 || p.facing) && i < p.x0[j].size(); i++)
      {
        const double w = p.x1[j][i] - p.x0[j][i];
        if (std::find(ids.begin(), ids.end(), p.group[j].at(i)) != ids.end() && w > widest)
        {
          widest = w, sheet = j, at = i;
        }
      }
    }
    if (sheet < 0)
    {
      return std::nullopt;  // no interval of the group: GROUPS
    }
    const double x0 = p.x0[sheet][at], x1 = p.x1[sheet][at];
    const bool open0 = std::abs(x0 + p.a) <= kSmpEdgeUm,
               open1 = std::abs(x1 - p.a) <= kSmpEdgeUm;
    if (!(open0 && open1) && !(x1 - x0 > 2.0 * t_um))
    {
      // No guaranteed point on the device's metal: GROUPS. A half-open interval too (ruling
      // WR-R53): its point 2 t inside the closed end would lie beyond the piece.
      return std::nullopt;
    }
    double x = 0.5 * (x0 + x1);
    if (open0 != open1)
    {
      x = open0 ? x1 - 2.0 * t_um : x0 + 2.0 * t_um;  // 2 t inside its one closed end
    }
    points[k] = {x, (sheet == 0) ? 0.0 : p.g};
  }
  return points;
}

std::vector<std::vector<double>> SectionGroupPoints(const StoredBuild &section,
                                                    std::span<const Station> stations,
                                                    int metal_side, int substrate_side,
                                                    double t_um)
{
  SectionProblem p;
  if (const auto refused = ReadSmpSectionProblem(section.entry.at("smp"), p))
  {
    throw std::runtime_error(fmt::format("the served section {}'s SMP is refused: {} ({})",
                                         section.row.name, refused->check, refused->what));
  }
  // Wall group k's SMP group ids: the entry's rep_conductors (the schema's row; a section's
  // SMP groups need not be numbered as its wall's). Unreadable or of another size: refused.
  std::vector<std::vector<int>> smp_groups;
  try
  {
    smp_groups = section.entry.at("rep_conductors").get<std::vector<std::vector<int>>>();
  }
  catch (const nlohmann::json::exception &)
  {
    smp_groups.clear();
  }
  if (smp_groups.size() != static_cast<std::size_t>(std::max(section.stored.groups, 0)))
  {
    throw std::runtime_error(fmt::format("the served section {}'s rep_conductors hold {} "
                                         "groups, its response {}",
                                         section.row.name, smp_groups.size(),
                                         section.stored.groups));
  }
  const auto frame_points = SectionGroupFramePoints(p, smp_groups, t_um);
  if (!frame_points)
  {
    return {};
  }
  const int s_z = SectionStationSz(substrate_side);  // WR-R22: the member's side alone
  std::vector<std::vector<double>> out(frame_points->size());
  for (const Station &station : stations)
  {
    const auto frame = FrameOfStation(station, metal_side, s_z);
    // THE GUARD (WR-R22 (iii)): the canonical own substrate (y < 0) lands on the member's
    // substrate side of its sheet, or the serving stops, named (a logic error).
    const double below[2] = {0.0, -1.0}, on[2] = {0.0, 0.0};
    if ((PlacedKnot(frame, below, 1.0)[2] - PlacedKnot(frame, on, 1.0)[2]) *
            substrate_side <=
        0.0)
    {
      throw std::logic_error(fmt::format(
          "SECTION-FRAME: the served section {} places its own substrate (y < 0) off the "
          "member's substrate side {} at the station xi = {}",
          section.row.name, substrate_side, station.xi));
    }
    for (std::size_t k = 0; k < out.size(); k++)
    {
      const auto x = PlacedKnot(frame, (*frame_points)[k].data(), 1.0);
      out[k].insert(out[k].end(), x.begin(), x.end());
    }
  }
  return out;
}

std::vector<ServedRecord> RecordsOfPlacement(const ServedPlacement &sp,
                                             const PlacementServing &s, std::int64_t row,
                                             std::size_t parts)
{
  std::vector<ServedRecord> out;
  for (std::size_t f = 0; f < parts; f++)
  {
    OwnerRecord &o = out.emplace_back().record;
    o.owner = sp.owner, o.row = row, o.field = {static_cast<std::int32_t>(f), 0};
    o.by = s.by, o.word = s.word;
    if (s.by != ServedBy::kStoredModel)
    {
      continue;  // its fallback's or raw: no stored model's numbers
    }
    const PlacementField &pf = s.fields.at(f);
    for (const double spread : pf.groups.spread)
    {
      o.departure = std::max(o.departure, spread);
    }
    if (pf.groups.conductors)
    {
      o.by = ServedBy::kSectionConductors, o.word = kConductorsWord;
      continue;
    }
    for (std::size_t t = 0; t < kServedTypes; t++)
    {
      const auto e =
          std::find_if(pf.energies.begin(), pf.energies.end(),
                       [&](const TypeEnergy &x) { return x.type == kServedTypeNames[t]; });
      if (e == pf.energies.end())
      {
        throw std::logic_error(fmt::format("owner {}: its served model stores no {} "
                                           "response in its owned sub-slots",
                                           sp.owner, kServedTypeNames[t]));
      }
      o.served[t] = e->energy;
    }
    out.back().cell_word = s.cell_word;  // the cell form (W5)
    o.cell_stored = pf.cell;
    o.pieces_without_d =
        (s.cell_word == kCellReadWord) ? 0 : static_cast<std::int64_t>(sp.sub_slots.size());
    for (const auto &slot : pf.slot_energies)  // the per-entry rows' units (W4d)
    {
      auto &u = out.back().units.emplace_back();
      u.fill(0.0);
      for (std::size_t t = 0; t < kServedTypes; t++)
      {
        for (const TypeEnergy &x : slot)
        {
          u[t] = (x.type == kServedTypeNames[t]) ? x.energy : u[t];
        }
      }
    }
  }
  return out;
}

namespace
{

// The packed form of a record (little-endian, as the hand-over's).
template <class T>
void Put(std::string &out, T v)
{
  out.append(reinterpret_cast<const char *>(&v), sizeof(T));
}
template <class T>
T Get(const std::vector<char> &in, std::size_t &at)
{
  if (in.size() - at < sizeof(T))
  {
    throw std::logic_error("the serving's gather: a truncated record");
  }
  T v;
  std::memcpy(&v, in.data() + at, sizeof(T));
  at += sizeof(T);
  return v;
}

void PutRecord(std::string &out, const ServedRecord &s)
{
  const OwnerRecord &r = s.record;
  Put(out, r.owner), Put(out, r.row), Put(out, s.run), Put(out, r.field.field);
  Put(out, r.field.part), Put(out, static_cast<std::uint8_t>(r.by));
  Put(out, static_cast<std::uint64_t>(r.word.size()));
  out.append(r.word);
  for (std::size_t t = 0; t < kServedTypes; t++)
  {
    Put(out, r.served[t]), Put(out, r.thin[t]);
  }
  Put(out, r.cell_device), Put(out, r.cell_device_d), Put(out, r.cell_bar);
  Put(out, r.cell_stored), Put(out, r.pieces_without_d), Put(out, r.residual);
  Put(out, r.departure);
  Put(out, static_cast<std::uint64_t>(s.units.size()));
  for (const auto &u : s.units)
  {
    for (const double x : u)
    {
      Put(out, x);
    }
  }
  Put(out, static_cast<std::uint64_t>(s.cell_word.size()));
  out.append(s.cell_word);
}

ServedRecord GetRecord(const std::vector<char> &in, std::size_t &at)
{
  ServedRecord s;
  OwnerRecord &r = s.record;
  r.owner = Get<std::int64_t>(in, at), r.row = Get<std::int64_t>(in, at);
  s.run = Get<std::int64_t>(in, at), r.field.field = Get<std::int32_t>(in, at);
  r.field.part = Get<std::uint8_t>(in, at);
  r.by = static_cast<ServedBy>(Get<std::uint8_t>(in, at));
  const auto n = Get<std::uint64_t>(in, at);
  if (in.size() - at < n)
  {
    throw std::logic_error("the serving's gather: a truncated word");
  }
  r.word.assign(in.data() + at, n), at += n;
  for (std::size_t t = 0; t < kServedTypes; t++)
  {
    r.served[t] = Get<double>(in, at), r.thin[t] = Get<double>(in, at);
  }
  r.cell_device = Get<double>(in, at), r.cell_device_d = Get<double>(in, at);
  r.cell_bar = Get<double>(in, at), r.cell_stored = Get<double>(in, at);
  r.pieces_without_d = Get<std::int64_t>(in, at), r.residual = Get<double>(in, at);
  r.departure = Get<double>(in, at);
  const auto units = Get<std::uint64_t>(in, at);
  if ((in.size() - at) / (kServedTypes * sizeof(double)) < units)
  {
    throw std::logic_error("the serving's gather: truncated units");
  }
  s.units.resize(units);
  for (auto &u : s.units)
  {
    for (double &x : u)
    {
      x = Get<double>(in, at);
    }
  }
  const auto w = Get<std::uint64_t>(in, at);
  if (in.size() - at < w)
  {
    throw std::logic_error("the serving's gather: a truncated cell word");
  }
  s.cell_word.assign(in.data() + at, w), at += w;
  return s;
}

}  // namespace

std::vector<ServedRecord> GatherServedRecords(const std::vector<ServedRecord> &records,
                                              MPI_Comm comm)
{
  std::string packed;
  for (const auto &r : records)
  {
    PutRecord(packed, r);
  }
  const std::vector<char> mine(packed.begin(), packed.end());
  const auto all = Mpi::GatherLarge(mine, 0, comm);
  std::vector<ServedRecord> out;
  for (std::size_t at = 0; at < all.size();)
  {
    out.push_back(GetRecord(all, at));
  }
  // The canonical order: the hand-over's owners (each its own record, run -1, before its
  // runs' by run), then the section homes' runs; within one, field then part (never the
  // ranks' order).
  const auto key = [](const ServedRecord &s)
  {
    const auto &r = s.record;
    return std::make_tuple(r.owner < 0, (r.owner < 0) ? s.run : r.owner, s.run,
                           r.field.field, r.field.part);
  };
  std::stable_sort(out.begin(), out.end(), [&](const ServedRecord &a, const ServedRecord &b)
                   { return key(a) < key(b); });
  return out;
}

}  // namespace palace::identv2
