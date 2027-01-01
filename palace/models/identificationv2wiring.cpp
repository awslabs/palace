// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2wiring.hpp"

#include <algorithm>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstring>
#include <exception>
#include <functional>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <fmt/format.h>
#include "models/identificationv2.hpp"
#include "models/identificationv2devicestage.hpp"
#include "models/identificationv2field.hpp"
#include "models/identificationv2geometry.hpp"
#include "models/identificationv2library.hpp"
#include "models/identificationv2mesh.hpp"
#include "models/identificationv2preflight.hpp"
#include "models/identificationv2sections.hpp"
#include "models/identificationv2serving.hpp"
#include "models/identificationv2split.hpp"
#include "models/identificationv2splitstage.hpp"
#include "models/identificationv2spread.hpp"
#include "models/identificationv2stationsmp.hpp"
#include "models/surfaceresponselibrarycheck.hpp"
#include "utils/communication.hpp"
#include "utils/npyarray.hpp"
#include "utils/outputdir.hpp"

namespace palace::identv2
{

namespace
{

// An int64 array's .npy bytes (C order, little-endian).
std::string NpyInt64(const std::vector<std::int64_t> &v, std::vector<std::size_t> shape)
{
  npy::NpyArray a;
  a.descr = "<i8";
  a.shape = std::move(shape);
  a.data.assign(reinterpret_cast<const char *>(v.data()), v.size() * sizeof(std::int64_t));
  return npy::FormatNpy(a);
}

std::string NpyFloat64(const std::vector<double> &v, std::vector<std::size_t> shape)
{
  npy::NpyArray a;
  a.descr = "<f8";
  a.shape = std::move(shape);
  a.data.assign(reinterpret_cast<const char *>(v.data()), v.size() * sizeof(double));
  return npy::FormatNpy(a);
}

// The layer whose least z is z exactly (P5 hands that z), -1 none: a2's rule.
std::int32_t LayerOfZ(const std::vector<double> &layer_z, double z)
{
  for (std::size_t l = 0; l < layer_z.size(); l++)
  {
    if (layer_z[l] == z)
    {
      return static_cast<std::int32_t>(l);
    }
  }
  return -1;
}

// The root's names on every rank, their count and sizes first (collective; bit for bit).
// The counts come from the root alone, so a size beyond one broadcast is refused on every
// rank alike, before the next collective.
std::vector<std::string> BroadcastNames(MPI_Comm comm,
                                        const std::vector<std::string> &names)
{
  std::vector<std::int64_t> head = {0, 0};
  std::vector<std::int64_t> sizes;
  std::string all;
  if (Mpi::Root(comm))
  {
    for (const auto &name : names)
    {
      sizes.push_back(static_cast<std::int64_t>(name.size()));
      all += name;
    }
    head = {static_cast<std::int64_t>(sizes.size()), static_cast<std::int64_t>(all.size())};
  }
  MPI_Bcast(head.data(), 2, MPI_INT64_T, 0, comm);
  if (head[0] > std::numeric_limits<int>::max() ||
      head[1] > std::numeric_limits<int>::max())
  {
    throw std::logic_error("the wiring: the index's build names exceed one broadcast");
  }
  sizes.resize(static_cast<std::size_t>(head[0]));
  all.resize(static_cast<std::size_t>(head[1]));
  MPI_Bcast(sizes.data(), static_cast<int>(head[0]), MPI_INT64_T, 0, comm);
  MPI_Bcast(all.data(), static_cast<int>(head[1]), MPI_CHAR, 0, comm);
  std::vector<std::string> out;
  std::size_t at = 0;
  for (const auto size : sizes)
  {
    out.push_back(all.substr(at, static_cast<std::size_t>(size)));
    at += static_cast<std::size_t>(size);
  }
  return out;
}

}  // namespace

LibraryProcess ProcessOfStoreIndex(const nlohmann::json &index, double length_scale)
{
  LibraryProcess p;
  const auto radius = index.find("MatchingRadius");
  if (radius != index.end() && radius->is_number())
  {
    p.R_um = radius->get<double>();
    p.R = p.R_um / length_scale;
  }
  const auto fab = index.find("Fabrication");
  if (fab == index.end() || !fab->is_object())
  {
    return p;
  }
  std::array<double, 5> five{};
  bool all = true;
  for (std::size_t k = 0; k < five.size(); k++)
  {
    const auto v = fab->find(std::string(kProfileNames[k]));
    all = all && v != fab->end() && v->is_number();
    five[k] = all ? v->get<double>() : 0.0;
  }
  p.profile = all ? std::optional(five) : std::nullopt;
  const auto unit = fab->find("LengthUnit");
  p.length_unit = (unit != fab->end() && unit->is_string()) ? unit->get<std::string>() : "";
  // The stations' process (P6-R103 G6): the three layers and the substrate, as read.
  const auto number = [](const nlohmann::json &o, const char *key) -> std::optional<double>
  {
    const auto v = o.is_object() ? o.find(key) : o.end();
    return (v != o.end() && v->is_number()) ? std::optional(v->get<double>())
                                            : std::nullopt;
  };
  const auto layers = fab->find("InterfaceLayers");
  std::array<std::array<double, 2>, 3> three{};
  bool held = layers != fab->end() && layers->is_object();
  for (std::size_t k = 0; held && k < kStationLayerNames.size(); k++)
  {
    const auto layer = layers->find(std::string(kStationLayerNames[k]));
    const auto th = layer != layers->end() ? number(*layer, "Thickness") : std::nullopt;
    const auto eps = layer != layers->end() ? number(*layer, "Permittivity") : std::nullopt;
    held = th && eps;
    three[k] = {th.value_or(0.0), eps.value_or(0.0)};
  }
  p.layers = held ? std::optional(three) : std::nullopt;
  p.substrate_permittivity = number(*fab, "SubstratePermittivity");
  return p;
}

nlohmann::json StationProcessOf(const LibraryProcess &process)
{
  if (process.R_um <= 0.0 || !process.profile || !process.layers ||
      !process.substrate_permittivity || LengthUnitMetres(process.length_unit) != 1.0e-6)
  {
    return nlohmann::json();
  }
  const auto &p = *process.profile;
  nlohmann::json layers = nlohmann::json::object();
  for (std::size_t k = 0; k < kStationLayerNames.size(); k++)
  {
    layers[std::string(kStationLayerNames[k])] = {(*process.layers)[k][0],
                                                  (*process.layers)[k][1]};
  }
  return {
      {"R", process.R_um},
      {"profile",
       {{"t", p[0]}, {"oe", p[1]}, {"angle_deg", p[2]}, {"r_top", p[3]}, {"r_bot", p[4]}}},
      {"layers", layers},
      {"eps_sub", *process.substrate_permittivity}};
}

std::string StationServingLimit(const LibraryProcess &process, double unit_m)
{
  if (std::abs(unit_m - 1.0e-6) > 1.0e-18)  // the twin's (and the station file's) test
  {
    return fmt::format(
        "IDENTIFICATION v2: NO STATION IS LOOKED UP ({}): the mesh's length unit is {:.9g} "
        "m, and the section builder reads stations in micrometres only: every station "
        "near a metal edge is left raw (a stated limit of identification v2: a device "
        "mesh in micrometres)",
        kMeshUnitWord, unit_m);
  }
  if (StationProcessOf(process).is_null())
  {
    return fmt::format(
        "IDENTIFICATION v2: NO STATION IS LOOKED UP ({}): the Version-4 index states no "
        "whole process for the stations (MatchingRadius, Fabrication's five profile "
        "numbers, InterfaceLayers SA / MS / MA, SubstratePermittivity and LengthUnit in "
        "micrometres): every station near a metal edge is left raw",
        kNoProcessWord);
  }
  return "";
}

std::string_view NotHandedWord(NotHanded cause)
{
  static constexpr std::array<std::string_view, kNotHandedCount> words = {
      "STATION-CHECK",
      "LOOP-KIND",
      "S-DEGENERATE",
      "DOMAIN",
      "NO-SUB-CLUSTER",
      "CONTENT (no lookup reason yet)",
      "OFF-LAYER",
      "NO-CUT",
      "OTHER",
      "OFF-PLANE",
      "METAL-SIDE-UNDECIDED"};
  return words.at(static_cast<std::size_t>(cause));
}

std::optional<NotHanded> SideWordOf(std::uint8_t flags)
{
  if (flags & split::kOwnerOffPlane)
  {
    return NotHanded::kOffPlane;
  }
  if (flags & split::kOwnerMetalSideUndecided)
  {
    return NotHanded::kMetalSideUndecided;
  }
  return std::nullopt;
}

HandedOwners HandedOwnersOf(const SplitStageInput &split_input,
                            const SplitStageResult &split,
                            const PreflightStageResult &preflight, const ClaimSet &claims,
                            std::span<const owners::KeptChain> chains)
{
  const split::OwnerList &list = split.owners.list;
  const SplitStageInput &sp = split_input;
  const std::size_t n = list.tier.size();
  std::vector<double> chain_length;  // the one owned length's input (OwnedLengthPm)
  for (const owners::KeptChain &c : chains)
  {
    chain_length.push_back(c.length);
  }
  if (preflight.owner_fate.size() != n)
  {
    throw std::logic_error("the wiring: the preflight's fates are not one an owner row");
  }
  std::vector<const split::CutProblem *> cut_of(n, nullptr);
  for (const split::CutProblem &cp : split.problems)
  {
    if (cp.owner >= 0)
    {
      cut_of.at(static_cast<std::size_t>(cp.owner)) = &cp;
    }
  }
  std::vector<const PreflightProblem *> formed_of(n, nullptr);
  for (const PreflightProblem &p : preflight.problems)
  {
    formed_of.at(static_cast<std::size_t>(p.owner)) = &p;
  }
  // A T2 row's claims: those its pieces HOLD by the split stage's own cover rule (P5-R34:
  // touching is never holding; ruling P6-R102 G3).
  std::vector<std::vector<std::int32_t>> t2_claims(n);
  const auto &t2_row = split.owners.t2_row;
  for (std::size_t i = 0; i < t2_row.size(); i++)
  {
    if (t2_row[i] >= 0)
    {
      split::SpansReason(split::CornerMemberPieces(split.split, i), claims, sp.chains,
                         sp.params.tau_id,
                         &t2_claims.at(static_cast<std::size_t>(t2_row[i])));
    }
  }
  HandedOwners h;
  h.spans.span_off = {0};
  h.spans.stretch_off = {0};
  for (std::size_t row = 0; row < n; row++)
  {
    const std::uint8_t tier = list.tier[row];
    if (tier == split::kTierContent)
    {
      h.not_handed[static_cast<std::size_t>(NotHanded::kContent)]++;
      continue;
    }
    if (tier != split::kTierCornerMember && tier != split::kTierWindow &&
        tier != split::kTierRawTruncCond)
    {
      continue;
    }
    h.rows++;
    const std::int8_t fate = preflight.owner_fate[row];
    const std::array<std::pair<std::int8_t, NotHanded>, 6> raw = {
        {{static_cast<std::int8_t>(OwnerOutcome::kStationCheck), NotHanded::kStationCheck},
         {static_cast<std::int8_t>(OwnerOutcome::kLoopKind), NotHanded::kLoopKind},
         {static_cast<std::int8_t>(OwnerOutcome::kDegenerateS), NotHanded::kDegenerateS},
         {static_cast<std::int8_t>(OwnerOutcome::kDomain), NotHanded::kDomain},
         {kFateNoSubCluster, NotHanded::kNoSubCluster},
         {kFateOffLayer, NotHanded::kOffLayer}}};
    const auto r = std::find_if(raw.begin(), raw.end(),
                                [fate](const auto &x) { return x.first == fate; });
    if (r != raw.end())
    {
      h.not_handed[static_cast<std::size_t>(r->second)]++;
      continue;
    }
    // Handed: a formed problem, OWN-COUNT or SHEET-SIDE (their reasons are the lookup's), a
    // tier-5 row; a row with a side word is RAW by it on every tier (P6-R123); a tier-2 or
    // tier-3 row with no cut is NO-CUT; any other fate, on every tier, is OTHER (P6-R124).
    if (const auto side = SideWordOf(list.flags.at(row)))
    {
      h.not_handed[static_cast<std::size_t>(*side)]++;
      // Its claim-kind-1 stretches as a handed row's below: their stations RAW by the word.
      const std::span<const std::int32_t> held =
          (tier == split::kTierCornerMember)
              ? std::span<const std::int32_t>(t2_claims[row])
              : std::span<const std::int32_t>(list.prov.data() + list.prov_off[row],
                                              list.prov.data() + list.prov_off[row + 1]);
      for (const std::int32_t c : held)
      {
        h.side_stretch.emplace(c, *side);
      }
      continue;
    }
    const bool cut_tier = tier != split::kTierRawTruncCond;
    if (cut_tier && cut_of[row] == nullptr)
    {
      h.not_handed[static_cast<std::size_t>(NotHanded::kNoCut)]++;
      continue;
    }
    if (fate != static_cast<std::int8_t>(OwnerOutcome::kFormed) &&
        fate != static_cast<std::int8_t>(OwnerOutcome::kOwnCount) &&
        fate != static_cast<std::int8_t>(OwnerOutcome::kSheetSide) &&
        fate != kFateNoProblem)
    {
      h.not_handed[static_cast<std::size_t>(NotHanded::kOther)]++;
      continue;
    }
    LookupOwner3D o;
    o.owner = static_cast<std::int64_t>(row);
    o.tier = tier;
    std::array<std::int32_t, 2> layers = {-1, -1};
    std::vector<std::vector<std::array<double, 2>>> S;
    if (tier == split::kTierRawTruncCond)
    {
      h.trunc_cond++;
    }
    else
    {
      const split::CutProblem *cp = cut_of[row];
      if (cp == nullptr || fate == kFateNoProblem)
      {
        throw std::logic_error("the wiring: a tier-2 or tier-3 owner without its problem");
      }
      layers = {LayerOfZ(sp.layer_z, cp->z0), LayerOfZ(sp.layer_z, cp->zf)};
      o.z = cp->z0 * sp.to_um;
      o.sheet = fmt::format("layer {:d} z {:.17g} um", layers[0], o.z);
      o.own_count = (fate == static_cast<std::int8_t>(OwnerOutcome::kOwnCount));
      h.own_count += o.own_count ? 1 : 0;
      h.sheet_side += (fate == static_cast<std::int8_t>(OwnerOutcome::kSheetSide)) ? 1 : 0;
      if (fate == static_cast<std::int8_t>(OwnerOutcome::kFormed))
      {
        if (formed_of.at(row) == nullptr)
        {
          throw std::logic_error("the wiring: a formed owner without its problem");
        }
        const PreflightProblem &p = *formed_of[row];
        o.problem = p.problem;
        o.box = true;  // a1's K record holds the member's own builder's box
        o.substrate_side = p.side;
        S = p.owned_um;  // the owned stretch: a corner's turn run (P6-R117)
        h.formed++;
      }
    }
    o.length_pm = OwnedLengthPm(list, row, chain_length, sp.to_um);
    for (auto k = list.span_off[row]; k < list.span_off[row + 1]; k++)
    {
      h.spans.span_chain.push_back(list.span_chain.at(k));
      h.spans.span_xi0.push_back(list.span_xi0.at(k));
      h.spans.span_xi1.push_back(list.span_xi1.at(k));
    }
    h.spans.span_off.push_back(static_cast<std::int64_t>(h.spans.span_chain.size()));
    h.spans.flags.push_back(list.flags[row]);
    // Its claim-kind-1 stretches: T2 the claims its pieces hold; T3, T5 its provenance.
    if (tier == split::kTierCornerMember)
    {
      const auto &held = t2_claims[row];
      h.spans.stretch.insert(h.spans.stretch.end(), held.begin(), held.end());
    }
    else
    {
      h.spans.stretch.insert(h.spans.stretch.end(), list.prov.begin() + list.prov_off[row],
                             list.prov.begin() + list.prov_off[row + 1]);
    }
    h.spans.stretch_off.push_back(static_cast<std::int64_t>(h.spans.stretch.size()));
    h.owners.push_back(std::move(o));
    h.owner_row.push_back(static_cast<std::int64_t>(row));
    h.layers.push_back(layers);
    h.S_um.push_back(std::move(S));
  }
  return h;
}

namespace
{

// A section problem in the spread's packed form (identificationv2spread.hpp): every member
// in its order, each number's bits kept (a structured binding: a member added fails to
// compile here).
void PutSectionProblem(SpreadWriter &w, const SectionProblem &p)
{
  const auto &[disc, R, a, facing, g, x0, x1, kind, group, own_group, kappa, wall_sheet,
               wall_x, wall_depth, wall_side, image_x, image_h, image_parity] = p;
  w.PutBytes(disc), w.Put(R), w.Put(a), w.Put(facing), w.Put(g);
  for (std::size_t j = 0; j < 2; j++)
  {
    w.PutVector(x0[j]), w.PutVector(x1[j]), w.PutVector(kind[j]), w.PutVector(group[j]);
  }
  w.Put(own_group), w.Put(kappa), w.PutVector(wall_sheet), w.PutVector(wall_x);
  w.PutVector(wall_depth), w.PutVector(wall_side), w.PutVector(image_x);
  w.PutVector(image_h), w.PutVector(image_parity);
}

SectionProblem GetSectionProblem(SpreadReader &in)
{
  SectionProblem p;
  auto &[disc, R, a, facing, g, x0, x1, kind, group, own_group, kappa, wall_sheet, wall_x,
         wall_depth, wall_side, image_x, image_h, image_parity] = p;
  disc = std::string(in.Bytes());
  R = in.Get<double>(), a = in.Get<double>(), facing = in.Get<bool>(), g = in.Get<double>();
  for (std::size_t j = 0; j < 2; j++)
  {
    x0[j] = in.Vector<double>(), x1[j] = in.Vector<double>();
    kind[j] = in.Vector<std::uint8_t>(), group[j] = in.Vector<std::int32_t>();
  }
  own_group = in.Get<std::int32_t>(), kappa = in.Get<double>();
  wall_sheet = in.Vector<std::uint8_t>(), wall_x = in.Vector<double>();
  wall_depth = in.Vector<double>(), wall_side = in.Vector<std::int8_t>();
  image_x = in.Vector<double>(), image_h = in.Vector<double>();
  image_parity = in.Vector<std::int8_t>();
  return p;
}

// The library's process in the packed form (its optional numbers with their presence).
template <class T>
void PutOptional(SpreadWriter &w, const std::optional<T> &v)
{
  w.Put(v.has_value()), w.Put(v.value_or(T{}));
}
template <class T>
std::optional<T> GetOptional(SpreadReader &in)
{
  const bool has = in.Get<bool>();
  const T v = in.Get<T>();
  return has ? std::optional<T>(v) : std::nullopt;
}
void PutProcess(SpreadWriter &w, const LibraryProcess &p)
{
  const auto &[R, R_um, profile, length_unit, layers, substrate_permittivity] = p;
  w.Put(R), w.Put(R_um), PutOptional(w, profile), w.PutBytes(length_unit);
  PutOptional(w, layers), PutOptional(w, substrate_permittivity);
}
LibraryProcess GetProcess(SpreadReader &in)
{
  LibraryProcess p;
  auto &[R, R_um, profile, length_unit, layers, substrate_permittivity] = p;
  R = in.Get<double>(), R_um = in.Get<double>();
  profile = GetOptional<std::array<double, 5>>(in), length_unit = std::string(in.Bytes());
  layers = GetOptional<std::array<std::array<double, 2>, 3>>(in);
  substrate_permittivity = GetOptional<double>(in);
  return p;
}

}  // namespace

bool StationsSliceable(const StationSmpInputs &in)
{
  const StationList &S = *in.stations;
  const SubStretches &U = *in.subs;
  const std::size_t n = S.s.size();
  const auto rows =
      [n](const std::vector<std::int64_t> &off, std::initializer_list<std::size_t> sizes)
  {
    if (off.size() < n + 1 || off[0] < 0)
    {
      return false;
    }
    for (std::size_t k = 0; k < n; k++)
    {
      if (off[k] > off[k + 1])
      {
        return false;
      }
    }
    return std::all_of(sizes.begin(), sizes.end(), [&](std::size_t size)
                       { return static_cast<std::uint64_t>(off[n]) <= size; });
  };
  const std::initializer_list<std::size_t> fields = {
      S.claim.size(), S.flags.size(), S.s_lo.size(),     S.s_hi.size(),
      S.kap.size(),   S.kR.size(),    S.h_facing.size(), S.sub_stretch.size(),
      S.u.size(),     S.n_m.size(),   S.n_z.size()};
  if (!std::all_of(fields.begin(), fields.end(),
                   [n](std::size_t size) { return n <= size; }) ||
      !rows(S.m_off, {S.m_sheet.size(), S.m_x_lo.size(), S.m_x_hi.size(),
                      S.m_conductor.size(), S.m_relation.size()}) ||
      !rows(S.w_off, {S.w_seg.size(), S.w_side.size()}))
  {
    return false;
  }
  const auto rates = static_cast<std::int64_t>(U.rate.size());
  for (std::size_t k = 0; k < n; k++)
  {
    const std::int32_t j = S.sub_stretch[k];
    if (S.claim[k] < 0 || static_cast<std::size_t>(S.claim[k]) >= in.claim_flags.size() ||
        j < 0 || static_cast<std::size_t>(j) >= U.r_off.size() || U.r_off[j] < 0 ||
        U.r_off[j] + 2 * (S.m_off[k + 1] - S.m_off[k]) + 4 * (S.w_off[k + 1] - S.w_off[k]) >
            rates)
    {
      return false;
    }
  }
  return true;
}

namespace
{

// The bytes station k adds to a block of PackStationBlock: its own row, its metal rows
// with their two rates each and its wall rows with their four.
std::size_t StationBlockBytes(const StationList &S, std::size_t k)
{
  const auto m = static_cast<std::size_t>(S.m_off[k + 1] - S.m_off[k]),
             ws = static_cast<std::size_t>(S.w_off[k + 1] - S.w_off[k]);
  return 2 * sizeof(std::uint8_t) + 5 * sizeof(double) + 3 * sizeof(std::array<double, 3>) +
         sizeof(std::int32_t) + 3 * sizeof(std::int64_t) +
         m * (2 * sizeof(std::uint8_t) + 4 * sizeof(double) + sizeof(std::int32_t)) +
         ws * (sizeof(std::array<double, 4>) + sizeof(std::int8_t) + 4 * sizeof(double));
}

// Stations [k0, k1) as one block of StationSmpsKernel: the inputs' scalars and process,
// each station's side (as StationSmpOf is handed it), its claim's flags, its own fields,
// its rows and its rates; its claim and sub-stretch are its place in the block.
std::string PackStationBlock(const StationSmpInputs &in, const LibraryProcess &process,
                             std::size_t k0, std::size_t k1, std::span<const int> side)
{
  const StationList &S = *in.stations;
  const SubStretches &U = *in.subs;
  const std::size_t n = k1 - k0;
  SpreadWriter w;
  w.Put(in.length_scale), w.Put(in.unit_m), w.Put(in.R_header);
  PutProcess(w, process);
  w.PutRange(side.data(), n);
  std::vector<std::uint8_t> claim_flags(n);
  std::vector<std::int64_t> m_off(n + 1), w_off(n + 1), r_off(n);
  std::vector<double> rate;
  for (std::size_t i = 0; i < n; i++)
  {
    const std::size_t k = k0 + i;
    claim_flags[i] = in.claim_flags[static_cast<std::size_t>(S.claim[k])];
    m_off[i] = S.m_off[k] - S.m_off[k0], w_off[i] = S.w_off[k] - S.w_off[k0];
    const std::int64_t r0 = U.r_off[static_cast<std::size_t>(S.sub_stretch[k])],
                       r1 = r0 + 2 * (S.m_off[k + 1] - S.m_off[k]) +
                            4 * (S.w_off[k + 1] - S.w_off[k]);
    r_off[i] = static_cast<std::int64_t>(rate.size());
    rate.insert(rate.end(), U.rate.begin() + r0, U.rate.begin() + r1);
  }
  m_off[n] = S.m_off[k1] - S.m_off[k0], w_off[n] = S.w_off[k1] - S.w_off[k0];
  w.PutVector(claim_flags);
  w.PutRange(S.flags.data() + k0, n), w.PutRange(S.s_lo.data() + k0, n);
  w.PutRange(S.s_hi.data() + k0, n), w.PutRange(S.kap.data() + k0, n);
  w.PutRange(S.kR.data() + k0, n), w.PutRange(S.h_facing.data() + k0, n);
  w.PutRange(S.u.data() + k0, n), w.PutRange(S.n_m.data() + k0, n);
  w.PutRange(S.n_z.data() + k0, n);
  const auto m0 = static_cast<std::size_t>(S.m_off[k0]),
             m = static_cast<std::size_t>(m_off[n]);
  w.PutVector(m_off);
  w.PutRange(S.m_sheet.data() + m0, m), w.PutRange(S.m_x_lo.data() + m0, m);
  w.PutRange(S.m_x_hi.data() + m0, m), w.PutRange(S.m_conductor.data() + m0, m);
  w.PutRange(S.m_relation.data() + m0, m);
  const auto w0 = static_cast<std::size_t>(S.w_off[k0]),
             ws = static_cast<std::size_t>(w_off[n]);
  w.PutVector(w_off);
  w.PutRange(S.w_seg.data() + w0, ws), w.PutRange(S.w_side.data() + w0, ws);
  w.PutVector(r_off), w.PutVector(rate);
  return std::move(w.out);
}

// A station's answer as StationSmpsKernel packs it, read back.
StationSmp TakeStationSmp(SpreadReader &in)
{
  StationSmp smp;
  smp.cause = std::string(in.Bytes());
  smp.weight_pm = in.Get<std::int64_t>(), smp.effective_side = in.Get<int>();
  if (smp.cause.empty())
  {
    smp.problem = GetSectionProblem(in);
  }
  return smp;
}

}  // namespace

std::vector<StationSmp> SpreadStationSmps(const StationSmpInputs &in,
                                          const LibraryProcess &process,
                                          const std::function<int(std::size_t)> &side_at,
                                          std::size_t k0, const RootSpread &spread,
                                          std::size_t &k1, std::size_t round_bytes)
{
  const StationList &S = *in.stations;
  std::size_t bytes = 0;
  for (k1 = k0; k1 < S.s.size() && bytes < round_bytes; k1++)
  {
    bytes += StationBlockBytes(S, k1);
  }
  std::vector<int> side(k1 - k0);
  for (std::size_t k = k0; k < k1; k++)
  {
    side[k - k0] = side_at(k);
  }
  // K blocks of about equal station counts, one a rank; block b is [lo[b], lo[b + 1]).
  const std::size_t K =
      std::min<std::size_t>(static_cast<std::size_t>(spread.Size()), k1 - k0);
  std::vector<std::size_t> lo(K + 1);
  for (std::size_t b = 0; b <= K; b++)
  {
    lo[b] = k0 + (k1 - k0) * b / K;
  }
  std::vector<StationSmp> out;
  try
  {
    std::vector<std::string> blocks(K);
    for (std::size_t b = 0; b < K; b++)
    {
      blocks[b] = PackStationBlock(
          in, process, lo[b], lo[b + 1],
          std::span<const int>(side).subspan(lo[b] - k0, lo[b + 1] - lo[b]));
    }
    const std::vector<std::string> replies = spread.Run(SpreadKind::kStationSmps, blocks);
    blocks.clear();
    out.reserve(k1 - k0);
    for (std::size_t b = 0; b < K; b++)
    {
      SpreadReader r{replies[b]};
      for (std::size_t k = lo[b]; k < lo[b + 1]; k++)
      {
        out.push_back(TakeStationSmp(r));
      }
      if (r.at != r.in.size())
      {
        throw std::runtime_error(
            "identification v2 wiring: a block's reply holds more than "
            "its stations' SMPs");
      }
    }
  }
  catch (const std::exception &)
  {
    out.clear();
  }
  return out;
}

std::string StationSmpsKernel(std::string_view block)
{
  SpreadReader in{block};
  StationSmpInputs smp_in;
  smp_in.length_scale = in.Get<double>(), smp_in.unit_m = in.Get<double>();
  smp_in.R_header = in.Get<double>();
  smp_in.process = StationProcessOf(GetProcess(in));
  const std::vector<int> side = in.Vector<int>();
  const std::vector<std::uint8_t> claim_flags = in.Vector<std::uint8_t>();
  StationList S;
  SubStretches U;
  S.flags = in.Vector<std::uint8_t>();
  S.s_lo = in.Vector<double>(), S.s_hi = in.Vector<double>();
  S.kap = in.Vector<double>(), S.kR = in.Vector<double>(), S.h_facing = in.Vector<double>();
  S.u = in.Vector<std::array<double, 3>>(), S.n_m = in.Vector<std::array<double, 3>>();
  S.n_z = in.Vector<std::array<double, 3>>();
  S.m_off = in.Vector<std::int64_t>(), S.m_sheet = in.Vector<std::uint8_t>();
  S.m_x_lo = in.Vector<double>(), S.m_x_hi = in.Vector<double>();
  S.m_conductor = in.Vector<std::int32_t>(), S.m_relation = in.Vector<std::uint8_t>();
  S.w_off = in.Vector<std::int64_t>(), S.w_seg = in.Vector<std::array<double, 4>>();
  S.w_side = in.Vector<std::int8_t>();
  U.r_off = in.Vector<std::int64_t>(), U.rate = in.Vector<double>();
  const std::size_t n = side.size();
  if (claim_flags.size() != n || in.at != in.in.size())
  {
    throw std::runtime_error("identification v2 wiring: a block of stations is malformed");
  }
  S.claim.resize(n), S.sub_stretch.resize(n);
  std::iota(S.claim.begin(), S.claim.end(), 0);
  std::iota(S.sub_stretch.begin(), S.sub_stretch.end(), 0);
  smp_in.stations = &S, smp_in.subs = &U, smp_in.claim_flags = claim_flags;
  bool process_checked = false;  // of smp_in.process, unchanged over the block
  SpreadWriter w;
  for (std::size_t i = 0; i < n; i++)
  {
    const StationSmp smp = StationSmpOf(smp_in, i, side[i], false, &process_checked);
    w.PutBytes(smp.cause), w.Put(smp.weight_pm), w.Put(smp.effective_side);
    if (smp.cause.empty())
    {
      PutSectionProblem(w, smp.problem);
    }
  }
  return std::move(w.out);
}

HandedStations StationsHandedOf(const DeviceStageResult &device,
                                const SplitStageInput &split_input,
                                const SplitStageResult &split,
                                const PreflightStageResult &preflight,
                                const LibraryProcess &process, const StationFacts &facts,
                                const std::map<std::int32_t, NotHanded> &side_stretch,
                                const RootSpread *spread)
{
  const auto started = std::chrono::steady_clock::now();
  HandedStations h;
  const StationList &S = device.stations.stations;
  h.rows = static_cast<std::int64_t>(S.s.size());
  const auto raw = [&](const std::string &word, std::size_t k)
  {
    auto &[n, length] = h.not_handed[word];
    n++;
    const double cell = S.s_hi[k] - S.s_lo[k];
    length +=
        std::isfinite(cell) ? cell / split_input.params.R : 0.0;  // else 0 R, its word
  };
  const bool mesh_unit = std::abs(facts.unit_m - 1.0e-6) > 1.0e-18;
  h.limit = StationServingLimit(process, facts.unit_m);
  h.length_scale = facts.length_scale;
  const bool limited = !h.limit.empty();
  StationSmpInputs in;
  in.stations = &S;
  in.subs = &device.stations.subs;
  in.claim_flags = device.claims.flags;
  in.length_scale = facts.length_scale;
  in.unit_m = facts.unit_m;
  in.R_header = facts.R_header;
  in.process = limited ? nlohmann::json() : StationProcessOf(process);
  bool process_checked = false;  // of in.process, unchanged over the loop
  // With the root's spread: the SMPs of a round of stations made over the ranks
  // (SpreadStationSmps), each taken below in the stations' order; a station's side there
  // is the one handed below (0 for a chain beyond the list: the loop stops at that station
  // before its SMP is read).
  const bool spread_smps = spread && !limited && StationsSliceable(in);
  const auto side_at = [&](std::size_t k) -> int
  {
    const std::int32_t c = (k < S.chain.size()) ? S.chain[k] : -1;
    if (c < 0 || static_cast<std::size_t>(c) >= split_input.chains.size())
    {
      return 0;
    }
    const std::int32_t l = split_input.chains[c].layer;
    return (l >= 0 && static_cast<std::size_t>(l) < preflight.layer_side.size())
               ? preflight.layer_side[l].side
               : 0;
  };
  std::vector<StationSmp> round;  // the SMPs of stations [round_lo, round_hi)
  std::size_t round_lo = 0, round_hi = 0;
  for (std::size_t k = 0; k < S.s.size(); k++)
  {
    if (limited)
    {
      raw(std::string(mesh_unit ? kMeshUnitWord : kNoProcessWord), k);
      continue;
    }
    const std::int32_t l = split_input.chains.at(S.chain[k]).layer;
    const int side = (l >= 0 && static_cast<std::size_t>(l) < preflight.layer_side.size())
                         ? preflight.layer_side[l].side
                         : 0;
    if (spread_smps && k == round_hi)
    {
      round_lo = k;
      round = SpreadStationSmps(in, process, side_at, k, *spread, round_hi);
    }
    // The SMP's text is read by nobody here (the cause, the problem, the weight and the
    // side are); the run's one process block is checked at the first station reaching it.
    StationSmp smp = (k - round_lo < round.size())
                         ? std::move(round[k - round_lo])
                         : StationSmpOf(in, k, side, false, &process_checked);
    if (!smp.cause.empty())
    {
      h.open_face += (smp.cause == "STATION-CHECK" &&
                      (device.claims.flags.at(S.claim[k]) & kClaimOpenFace))
                         ? 1
                         : 0;
      raw(smp.cause, k);
      continue;
    }
    // A T1 station of a home whose owner row carries a side word: RAW by it (P6-R123).
    const auto &home_row = split.owners.home_row;
    const std::int64_t hr = (S.claim_kind[k] == kClaimKindT1 && S.stretch[k] >= 0 &&
                             static_cast<std::size_t>(S.stretch[k]) < home_row.size())
                                ? home_row[static_cast<std::size_t>(S.stretch[k])]
                                : -1;
    if (const auto side =
            (hr >= 0) ? SideWordOf(split.owners.list.flags.at(static_cast<std::size_t>(hr)))
                      : std::nullopt)
    {
      raw(std::string(NotHandedWord(*side)), k);
      continue;
    }
    // A 3D stretch's station whose stretch a row RAW by a side word holds: RAW by it.
    const auto held = (S.claim_kind[k] == kClaimKind3D) ? side_stretch.find(S.stretch[k])
                                                        : side_stretch.end();
    if (held != side_stretch.end())
    {
      raw(std::string(NotHandedWord(held->second)), k);
      continue;
    }
    // A member: handed, its cell in mesh units as the station file writes it (x k).
    LookupStations &L = h.stations;
    L.claim_kind.push_back(S.claim_kind[k]);
    L.stretch.push_back(S.stretch[k]);
    L.claim.push_back(S.claim[k]);
    L.s_lo.push_back(S.s_lo[k] * facts.length_scale);
    L.s_hi.push_back(S.s_hi[k] * facts.length_scale);
    h.chain.push_back(S.chain[k]);
    h.effective_side.push_back(static_cast<std::int8_t>(smp.effective_side));
    h.facing_up_um.push_back(S.h_facing[k] * facts.length_scale *
                             ((S.n_z[k][2] > 0.0) ? 1.0 : -1.0));
    LookupStation st;
    st.station = static_cast<std::int64_t>(k);
    st.problem = std::move(smp.problem);
    st.substrate_side = side;
    st.sheet = fmt::format("layer {:d} z {:.17g} um", l,
                           split_input.layer_z.at(l) * split_input.to_um);
    st.length_pm = smp.weight_pm;
    L.problems.push_back(std::move(st));
  }
  h.seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
  return h;
}

void CheckStationLedger(const HandedStations &handed)
{
  const auto &L = handed.stations;
  const std::size_t n = L.problems.size();
  if (L.claim_kind.size() != n || L.stretch.size() != n || L.claim.size() != n ||
      L.s_lo.size() != n || L.s_hi.size() != n)
  {
    throw std::logic_error("the station ledger: the handed columns differ in length");
  }
  for (std::size_t i = 0; i < n; i++)
  {
    const std::int64_t row = L.problems[i].station;
    if (row < 0 || row >= handed.rows || (i > 0 && !(L.problems[i - 1].station < row)))
    {
      throw std::logic_error("the station ledger: handed rows not strictly increasing "
                             "within the list at " +
                             std::to_string(i));
    }
  }
  std::int64_t raw = 0;
  for (const auto &[word, count] : handed.not_handed)
  {
    raw += count.first;
  }
  if (static_cast<std::int64_t>(n) + raw != handed.rows)
  {
    throw std::logic_error(fmt::format("the station ledger: {:d} handed + {:d} not handed "
                                       "against {:d} rows of the StationList",
                                       n, raw, handed.rows));
  }
}

void CheckSectionFrames(const Library &library, const HandedStations &handed,
                        const StationAnswers &answers)
{
  const auto &L = handed.stations;
  if (handed.facing_up_um.size() != L.problems.size() ||
      answers.answers.size() > L.problems.size())
  {
    throw std::logic_error("SECTION-FRAME: the facing heights or answers are not one a "
                           "handed station");
  }
  // Within2D holds |g - g'| <= t_R R exactly; this comparison's own roundings (the
  // difference, t_R R, the widening) stay inside 8 epsilon of t.
  const double widen = 1.0 + 8.0 * std::numeric_limits<double>::epsilon();
  for (std::size_t i = 0; i < answers.answers.size(); i++)
  {
    const double up = handed.facing_up_um[i],
                 t = kMatchingToleranceR * L.problems[i].problem.R;
    for (const LookupCandidate &c : answers.answers[i].candidates)
    {
      const auto &section = library.entries.at(c.entry).section;
      if (section && section->facing &&
          !(std::abs(c.placed.s_z * section->g - up) <= t * widen))
      {
        throw std::logic_error(fmt::format(
            "SECTION-FRAME: the stored section {} places its facing sheet at {:.17g} um "
            "along e_z at station {:d}, the device's at {:.17g} um (t {:.17g} um)",
            library.entries[c.entry].build.row.name, c.placed.s_z * section->g,
            L.problems[i].station, up, t));
      }
    }
  }
}

void CheckLedger(const HandedOwners &handed, const std::vector<std::uint8_t> &tier)
{
  for (std::size_t i = 1; i < handed.owner_row.size(); i++)
  {
    if (!(handed.owner_row[i - 1] < handed.owner_row[i]))
    {
      throw std::logic_error("the wiring's ledger: owner_row not strictly increasing at " +
                             std::to_string(i));
    }
  }
  std::int64_t rows = 0, content = 0, raw = 0;
  for (const std::uint8_t t : tier)
  {
    rows += (t == split::kTierCornerMember || t == split::kTierWindow ||
             t == split::kTierRawTruncCond)
                ? 1
                : 0;
    content += (t == split::kTierContent) ? 1 : 0;
  }
  for (std::size_t c = 0; c < kNotHandedCount; c++)
  {
    raw += (c == static_cast<std::size_t>(NotHanded::kContent)) ? 0 : handed.not_handed[c];
  }
  const auto handed_n = static_cast<std::int64_t>(handed.owner_row.size());
  if (handed_n + raw != rows || rows != handed.rows ||
      handed.not_handed[static_cast<std::size_t>(NotHanded::kContent)] != content ||
      handed.formed + handed.trunc_cond + handed.own_count + handed.sheet_side != handed_n)
  {
    throw std::logic_error(fmt::format(
        "the wiring's ledger: {:d} handed + {:d} not handed against {:d} rows of tiers 2, "
        "3 "
        "and 5; CONTENT {:d} against {:d} rows of tier 4",
        handed_n, raw, rows,
        handed.not_handed[static_cast<std::size_t>(NotHanded::kContent)], content));
  }
}

std::vector<owners::KeptChain> KeptChainsOf(const std::vector<KeptPolyline> &kept,
                                            const std::vector<std::vector<Point3>> &n_metal)
{
  if (kept.size() != n_metal.size())
  {
    throw std::logic_error("the wiring: kept polylines and metal normals of other counts");
  }
  std::vector<owners::KeptChain> chains(kept.size());
  for (std::size_t c = 0; c < kept.size(); c++)
  {
    const KeptPolyline &k = kept[c];
    owners::KeptChain &out = chains[c];
    out.x = k.x;
    out.closed = k.loop;
    out.xi.assign(k.s.begin(), k.s.begin() + static_cast<std::ptrdiff_t>(k.x.size()));
    out.length = k.s.empty() ? 0.0 : k.s.back();  // a loop's s holds its whole length last
    out.n_metal = n_metal[c];
  }
  return chains;
}

PlaneMetalFunction SheetMetalFunction(const HandedOwners &handed,
                                      const std::vector<PlanSheet> &sheets, double to_um,
                                      double R)
{
  std::map<std::int64_t, std::size_t> at;
  for (std::size_t i = 0; i < handed.owners.size(); i++)
  {
    at[handed.owners[i].owner] = i;
  }
  return [&handed, &sheets, at = std::move(at), to_um,
          R](std::int64_t owner, int plane, const std::array<double, 2> &xy) -> PlaneMetal
  {
    const auto i = at.find(owner);
    if (i == at.end() || (plane != 0 && plane != 1))
    {
      throw std::logic_error("the wiring's metal function: owner " + std::to_string(owner) +
                             " or plane " + std::to_string(plane) + " not handed");
    }
    const std::int32_t layer = handed.layers[i->second][static_cast<std::size_t>(plane)];
    if (layer < 0)
    {
      return {-1, std::numeric_limits<double>::infinity()};
    }
    const ProbeRead r = ReadProbe(sheets.at(static_cast<std::size_t>(layer)),
                                  {xy[0] / to_um, xy[1] / to_um}, R);
    return {r.metal ? r.cond : -1, r.d * to_um};
  };
}

std::vector<std::vector<std::array<double, 2>>>
MappedStretchOf(const PlacedFrame &placed,
                const std::vector<std::vector<std::array<double, 2>>> &S_um)
{
  // x = (x_u - O_p) M_p^T: M_p (row-major) is orthogonal, its inverse its transpose.
  const auto &O = placed.origin;
  const auto &M = placed.frame;
  std::vector<std::vector<std::array<double, 2>>> out;
  for (const auto &polyline : S_um)
  {
    auto &mapped = out.emplace_back();
    for (const auto &p : polyline)
    {
      const double d0 = p[0] - O[0], d1 = p[1] - O[1];
      mapped.push_back({d0 * M[0] + d1 * M[1], d0 * M[2] + d1 * M[3]});
    }
  }
  return out;
}

std::map<std::string, std::string> MappedStretchFiles(const HandOver &handover,
                                                      const HandedOwners &handed)
{
  if (handover.owners.size() != handed.owners.size())
  {
    throw std::logic_error(
        "the wiring: the hand-over and the owners handed differ in size");
  }
  std::vector<std::int64_t> cand_off = {0}, poly_off = {0};
  std::vector<double> xy;
  for (std::size_t o = 0; o < handover.owners.size(); o++)
  {
    for (const LookupCandidate &c : handover.owners[o].candidates)
    {
      for (const auto &polyline : MappedStretchOf(c.placed, handed.S_um[o]))
      {
        for (const auto &p : polyline)
        {
          xy.push_back(p[0]), xy.push_back(p[1]);
        }
        poly_off.push_back(static_cast<std::int64_t>(xy.size() / 2));
      }
      cand_off.push_back(static_cast<std::int64_t>(poly_off.size() - 1));
    }
  }
  return {{"mapped_stretch_cand_off.npy", NpyInt64(cand_off, {cand_off.size()})},
          {"mapped_stretch_poly_off.npy", NpyInt64(poly_off, {poly_off.size()})},
          {"mapped_stretch_xy.npy", NpyFloat64(xy, {xy.size() / 2, 2})}};
}

std::map<std::string, std::string> WiringDumpFiles(const HandOver &handover,
                                                   const HandedOwners &handed)
{
  auto files = MappedStretchFiles(handover, handed);
  files["owner_row.npy"] = NpyInt64(handed.owner_row, {handed.owner_row.size()});
  return files;
}

std::string WiringLine(const HandedOwners &handed, const HandedStations &stations,
                       const HandOver &handover, std::size_t files, double seconds)
{
  const auto &nh = handed.not_handed;
  std::string raw;
  for (const auto &[word, count] : stations.not_handed)
  {
    raw += fmt::format("{}{} {:d} ({:.6g} R)", raw.empty() ? "" : ", ", word, count.first,
                       count.second);
  }
  return fmt::format(
      "IDENTIFICATION v2: the wiring (package P6): owners of tiers 2, 3 and 5 {:d}: handed "
      "{:d} (formed {:d}, TRUNC-COND {:d}, OWN-COUNT {:d}, SHEET-SIDE {:d}), not handed "
      "(RAW) STATION-CHECK {:d}, LOOP-KIND {:d}, S-DEGENERATE {:d}, DOMAIN {:d}, "
      "NO-SUB-CLUSTER {:d}, OFF-LAYER {:d}, NO-CUT {:d}, OFF-PLANE {:d}, "
      "METAL-SIDE-UNDECIDED "
      "{:d}, OTHER {:d}; tier 4: {} {:d}; "
      "stations {:d}: handed {:d}, not handed (RAW) "
      "{} (OPEN-FACE within STATION-CHECK {:d}; {:.3f} s); the lookup: {}; written: {:d} "
      "files of the hand-over's dump; nothing applied; {:.3f} s\n{}",
      handed.rows, handed.owners.size(), handed.formed, handed.trunc_cond, handed.own_count,
      handed.sheet_side, nh[0], nh[1], nh[2], nh[3], nh[4], nh[6], nh[7], nh[9], nh[10],
      nh[8], NotHandedWord(NotHanded::kContent), nh[5], stations.rows,
      stations.stations.problems.size(), raw.empty() ? "none" : raw, stations.open_face,
      stations.seconds, handover.summary, files, seconds,
      stations.limit.empty() ? "" : stations.limit + "\n");
}

LibraryProcess Version4Process(const ResponseCorrection &request, double length_scale,
                               MPI_Comm comm)
{
  // The root's one read: its refusal's words, or the index's MatchingRadius and Fabrication
  // (the process's fields) as JSON text; both broadcast, the process formed from the text.
  std::vector<std::string> read = {"", ""};
  try
  {
    StoreReadOptions options;
    options.developer = request.developer;
    const std::filesystem::path store =
        std::filesystem::path(request.library).parent_path();
    const StoreIndex index =
        Mpi::Root(comm) ? ReadStoreIndex(store, options) : StoreIndex{};
    nlohmann::json fields = nlohmann::json::object();
    for (const char *key : {"MatchingRadius", "Fabrication"})
    {
      if (!index.refusal && index.fields.contains(key))
      {
        fields[key] = index.fields[key];
      }
    }
    read = {index.refusal ? index.refusal->check + ": " + index.refusal->what : "",
            fields.dump()};
  }
  catch (const std::exception &e)
  {
    read[0] = e.what();
  }
  read = BroadcastNames(comm, read);
  MFEM_VERIFY(read[0].empty(), "IDENTIFICATION v2 STOP at the load: the Version-4 index "
                                   << request.library
                                   << " could not be read or parsed for the library's "
                                   << "process (" << read[0] << "); a named stop of "
                                   << "version 2 ends the run before the solve.");
  return ProcessOfStoreIndex(nlohmann::json::parse(read[1]), length_scale);
}

WiringRoot WiringRootOf(const EdgeClassification &classification, const ChainSet &chains,
                        const DeviceStageResult &device, const SplitStageInput &split_input,
                        const SplitStageResult &split, PreflightStageResult &&preflight,
                        const LibraryProcess &process, const StationFacts &facts,
                        const RootSpread *spread)
{
  WiringRoot w;
  std::vector<std::vector<Point3>> n_metal;
  for (const EdgeChain &chain : chains.chains)
  {
    n_metal.push_back(KeptMetalNormals(classification, chain));
  }
  w.chains = KeptChainsOf(device.kept, n_metal);
  w.handed = HandedOwnersOf(split_input, split, preflight, device.claims, w.chains);
  CheckLedger(w.handed, split.owners.list.tier);
  w.stations = StationsHandedOf(device, split_input, split, preflight, process, facts,
                                w.handed.side_stretch, spread);
  CheckStationLedger(w.stations);
  w.sheets = std::move(preflight.sheets);
  w.to_um = split_input.to_um;
  w.R = split_input.params.R;
  w.conductor_attributes = ConductorAttributesOf(device.metal.conductors, classification);
  w.conductor_name = device.metal.conductors.name;
  return w;
}

std::vector<std::int64_t> BroadcastOwnerRows(MPI_Comm comm, std::vector<std::int64_t> rows)
{
  auto n = static_cast<std::int64_t>(rows.size());
  Mpi::Broadcast(1, &n, 0, comm);
  rows.resize(static_cast<std::size_t>(n));
  Mpi::BroadcastLarge(n, rows.data(), 0, comm);
  return rows;
}

Version4LoadCheck ReadVersion4LoadCheckOnEveryRank(
    const config::ElectrostaticSolverData::ResponseCorrectionData &request,
    double length_scale, MPI_Comm comm)
{
  Version4LoadCheck check;
  std::string refusal;
  try
  {
    check = ReadVersion4LoadCheck(request, length_scale);
    refusal = check.library.refusal;
  }
  catch (const std::exception &e)
  {
    refusal = e.what();
  }
  int read = refusal.empty() ? 1 : 0;
  Mpi::GlobalMin(1, &read, comm);
  MFEM_VERIFY(read == 1,
              "IDENTIFICATION v2 STOP: a rank could not read the Version-4 "
              "index the check at load read ("
                  << request.library << "): "
                  << (refusal.empty() ? "another rank's read was refused" : refusal)
                  << "; the check after the mesh cannot run; a named stop of "
                  << "version 2 ends the run.");
  return check;
}

namespace
{

// A string's size and bytes appended (SpreadSheetContacts' messages).
void AppendSized(std::string &out, std::string_view s)
{
  const auto n = static_cast<std::int64_t>(s.size());
  out.append(reinterpret_cast<const char *>(&n), sizeof(n)), out.append(s);
}

// The sized string at `at` (false: not this message's form).
bool TakeSized(const std::string &bytes, std::size_t &at, std::string &s)
{
  std::int64_t n = 0;
  if (at + sizeof(n) > bytes.size())
  {
    return false;
  }
  std::memcpy(&n, bytes.data() + at, sizeof(n));
  at += sizeof(n);
  if (n < 0 || n > static_cast<std::int64_t>(bytes.size() - at))
  {
    return false;
  }
  s = bytes.substr(at, static_cast<std::size_t>(n)), at += static_cast<std::size_t>(n);
  return true;
}

// A message of any size, point to point, chunked at INT_MAX.
void SendBytes(MPI_Comm comm, int to, int tag, const std::string &out)
{
  const auto n = static_cast<std::int64_t>(out.size());
  MPI_Send(&n, 1, MPI_INT64_T, to, tag, comm);
  for (std::int64_t at = 0; at < n; at += INT_MAX)
  {
    const auto k = static_cast<int>(std::min<std::int64_t>(INT_MAX, n - at));
    MPI_Send(out.data() + at, k, MPI_CHAR, to, tag, comm);
  }
}

std::string RecvBytes(MPI_Comm comm, int from, int tag)
{
  std::int64_t n = 0;
  MPI_Recv(&n, 1, MPI_INT64_T, from, tag, comm, MPI_STATUS_IGNORE);
  std::string bytes(static_cast<std::size_t>(n), '\0');
  for (std::int64_t at = 0; at < n; at += INT_MAX)
  {
    const auto k = static_cast<int>(std::min<std::int64_t>(INT_MAX, n - at));
    MPI_Recv(bytes.data() + at, k, MPI_CHAR, from, tag, comm, MPI_STATUS_IGNORE);
  }
  return bytes;
}

// One build's contacts as ReadSheetContacts reads an unrefused build, appended: a flag
// (0: the read threw: left to the root; 1: read; 3: read and refused), the refusal's words,
// the rows' count and each row's vertex, x and group.
void AppendContacts(std::string &out, const std::filesystem::path &store,
                    const std::string &name, const std::string &json_bytes)
{
  SheetContacts c;
  try
  {
    StoredBuild build;
    build.row.name = name, build.entry = nlohmann::json::parse(json_bytes);
    c = ReadSheetContacts(store, build);
  }
  catch (...)
  {
    out.push_back('\0');
    return;
  }
  out.push_back(c.refusal ? '\3' : '\1');
  if (c.refusal)
  {
    AppendSized(out, c.refusal->check), AppendSized(out, c.refusal->what);
  }
  const auto n = static_cast<std::int64_t>(c.rows.size());
  out.append(reinterpret_cast<const char *>(&n), sizeof(n));
  for (const auto &row : c.rows)
  {
    out.append(reinterpret_cast<const char *>(&row.vertex), sizeof(row.vertex));
    out.append(reinterpret_cast<const char *>(row.x.data()), sizeof(row.x));
    out.append(reinterpret_cast<const char *>(&row.group), sizeof(row.group));
  }
}

// The contacts AppendContacts appended at `at`, into `c` (none: the read threw); false: not
// its form (the rest of the block is left to the root).
bool TakeContacts(const std::string &bytes, std::size_t &at,
                  std::optional<SheetContacts> &c)
{
  c.reset();
  const char flag = at < bytes.size() ? bytes[at++] : '\xff';
  if (flag == '\0' || (flag != '\1' && flag != '\3'))
  {
    return flag == '\0';
  }
  auto &s = c.emplace();
  if (flag == '\3' && !(TakeSized(bytes, at, s.refusal.emplace().check) &&
                        TakeSized(bytes, at, s.refusal->what)))
  {
    return false;
  }
  std::int64_t n = 0;
  constexpr std::size_t row = 2 * sizeof(std::int32_t) + 3 * sizeof(double);
  if (at + sizeof(n) > bytes.size())
  {
    return false;
  }
  std::memcpy(&n, bytes.data() + at, sizeof(n));
  at += sizeof(n);
  if (n < 0 || static_cast<std::uint64_t>(n) > (bytes.size() - at) / row)
  {
    return false;
  }
  s.rows.resize(static_cast<std::size_t>(n));
  for (auto &r : s.rows)
  {
    std::memcpy(&r.vertex, bytes.data() + at, sizeof(r.vertex)), at += sizeof(r.vertex);
    std::memcpy(r.x.data(), bytes.data() + at, sizeof(r.x)), at += sizeof(r.x);
    std::memcpy(&r.group, bytes.data() + at, sizeof(r.group)), at += sizeof(r.group);
  }
  return true;
}

}  // namespace

// The read is the file system's latency per file (REPORT step 315).
std::map<std::string, EntryFiles> SpreadEntryFiles(MPI_Comm comm,
                                                   const std::filesystem::path &store,
                                                   const std::vector<std::string> &root,
                                                   EntryFilesReadings &readings)
{
  constexpr int kTag = 7926;  // the store read's point-to-point messages
  const std::vector<std::string> names = BroadcastNames(comm, root);
  const int P = Mpi::Size(comm), me = Mpi::Rank(comm);
  const auto lo = [&](int r)
  { return static_cast<std::size_t>(static_cast<std::int64_t>(names.size()) * r / P); };
  std::string out;  // per name: flags (json, npz, npz_unknown), the json's size, its bytes
  const auto read_start = std::chrono::steady_clock::now();
  double own[2] = {0.0, 0.0};   // this rank's seconds and file operations in its block
  std::int64_t path_calls = 0;  // as ReadEntryFiles makes them
  try
  {
    for (auto k = lo(me); k < lo(me + 1); k++)
    {
      const EntryFiles f = ReadEntryFiles(store, names[k], &path_calls);
      const std::int64_t size = f.json ? static_cast<std::int64_t>(f.json->size()) : -1;
      out.push_back(static_cast<char>(2 * f.npz + 4 * f.npz_unknown));
      out.append(reinterpret_cast<const char *>(&size), sizeof(size));
      out.append(f.json ? *f.json : std::string());
    }
  }
  catch (...)
  {
    out.assign(1, '\xff');  // this block left to the root
  }
  own[0] =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - read_start).count();
  own[1] = static_cast<double>(path_calls);
  readings = EntryFilesReadings{};
  std::vector<double> all(me == 0 ? 2 * static_cast<std::size_t>(P) : 0);
  MPI_Gather(own, 2, MPI_DOUBLE, all.data(), 2, MPI_DOUBLE, 0, comm);
  if (me == 0)
  {
    std::vector<double> seconds(static_cast<std::size_t>(P));
    for (int r = 0; r < P; r++)
    {
      seconds[r] = all[2 * r];
      if (r == 0 || seconds[r] > readings.slowest_seconds)
      {
        readings.slowest_seconds = seconds[r], readings.slowest_rank = r;
      }
      readings.most_operations =
          std::max(readings.most_operations, static_cast<std::int64_t>(all[2 * r + 1]));
    }
    std::nth_element(seconds.begin(), seconds.begin() + (P - 1) / 2, seconds.end());
    readings.median_seconds = seconds[(P - 1) / 2];
  }
  std::map<std::string, EntryFiles> files;
  const auto unpack = [&](const std::string &bytes, int r)
  {
    std::size_t at = 0;
    if (bytes.size() == 1 && bytes[0] == '\xff')
    {
      return;  // the rank could not read its block
    }
    for (auto k = lo(r); k < lo(r + 1); k++)
    {
      std::int64_t size = 0;
      if (at + 1 + sizeof(size) > bytes.size())
      {
        return;  // not this block's form: left to the root
      }
      EntryFiles f;
      f.npz = (bytes[at] & 2) != 0, f.npz_unknown = (bytes[at] & 4) != 0;
      std::memcpy(&size, bytes.data() + at + 1, sizeof(size));
      at += 1 + sizeof(size);
      if (size > static_cast<std::int64_t>(bytes.size() - at))
      {
        return;
      }
      if (size >= 0)
      {
        f.json = bytes.substr(at, static_cast<std::size_t>(size));
        at += static_cast<std::size_t>(size);
      }
      files.emplace(names[k], std::move(f));
    }
    readings.blocks++;
  };
  if (me != 0)
  {
    const auto n = static_cast<std::int64_t>(out.size());
    MPI_Send(&n, 1, MPI_INT64_T, 0, kTag, comm);
    for (std::int64_t at = 0; at < n; at += INT_MAX)
    {
      const auto k = static_cast<int>(std::min<std::int64_t>(INT_MAX, n - at));
      MPI_Send(out.data() + at, k, MPI_CHAR, 0, kTag, comm);
    }
    return files;
  }
  unpack(out, 0);
  for (int r = 1; r < P; r++)
  {
    std::int64_t n = 0;
    MPI_Recv(&n, 1, MPI_INT64_T, r, kTag, comm, MPI_STATUS_IGNORE);
    std::string bytes(static_cast<std::size_t>(n), '\0');
    for (std::int64_t at = 0; at < n; at += INT_MAX)
    {
      const auto k = static_cast<int>(std::min<std::int64_t>(INT_MAX, n - at));
      MPI_Recv(bytes.data() + at, k, MPI_CHAR, r, kTag, comm, MPI_STATUS_IGNORE);
    }
    unpack(bytes, r);
  }
  return files;
}

std::map<std::string, SheetContacts>
SpreadSheetContacts(MPI_Comm comm, const std::filesystem::path &store,
                    const std::vector<std::pair<std::string, std::string>> &root,
                    int &blocks)
{
  constexpr int kTag = 7927;  // the contacts' point-to-point messages (and kTag + 1)
  const int P = Mpi::Size(comm), me = Mpi::Rank(comm);
  const auto lo = [&](int r)
  { return static_cast<std::size_t>(static_cast<std::int64_t>(root.size()) * r / P); };
  for (int r = 1; me == 0 && r < P; r++)
  {
    std::string block;  // block r's names and entry.json's bytes (empty: left to the root)
    try
    {
      for (auto k = lo(r); k < lo(r + 1); k++)
      {
        AppendSized(block, root[k].first), AppendSized(block, root[k].second);
      }
    }
    catch (...)
    {
      block.clear();
    }
    SendBytes(comm, r, kTag, block);
  }
  std::string out;  // this rank's contacts, in its block's order
  const std::string in = me == 0 ? std::string() : RecvBytes(comm, 0, kTag);
  try
  {
    if (me == 0)
    {
      for (auto k = lo(0); k < lo(1); k++)
      {
        AppendContacts(out, store, root[k].first, root[k].second);
      }
    }
    std::string name, bytes;
    for (std::size_t at = 0; at < in.size();)
    {
      if (!TakeSized(in, at, name) || !TakeSized(in, at, bytes))
      {
        throw std::runtime_error("the contacts' block: not its form");
      }
      AppendContacts(out, store, name, bytes);
    }
  }
  catch (...)
  {
    out.assign(1, '\xff');  // this block left to the root
  }
  std::map<std::string, SheetContacts> contacts;
  if (me != 0)
  {
    SendBytes(comm, 0, kTag + 1, out);
    return contacts;
  }
  const auto unpack = [&](const std::string &bytes, int r)
  {
    std::size_t at = 0;
    std::optional<SheetContacts> c;
    for (auto k = lo(r); k < lo(r + 1); k++)
    {
      if (!TakeContacts(bytes, at, c))
      {
        return;  // not this block's form: the rest left to the root
      }
      if (c)
      {
        contacts.emplace(root[k].first, std::move(*c));
      }
    }
    blocks++;
  };
  unpack(out, 0);
  for (int r = 1; r < P; r++)
  {
    unpack(RecvBytes(comm, r, kTag + 1), r);
  }
  return contacts;
}

std::vector<std::pair<std::string, std::string>>
OfferedContactBuilds(const Library &library, const LibraryLookup &lookup,
                     const std::map<std::string, EntryFiles> &files)
{
  std::vector<std::pair<std::string, std::string>> offered;
  for (const std::size_t i : lookup.Entries3D())
  {
    const StoredBuild &build = library.entries.at(i).build;
    const auto f = files.find(build.row.name);
    if (!build.refusal && f != files.end() && f->second.json)
    {
      offered.emplace_back(build.row.name, *f->second.json);
    }
  }
  return offered;
}

namespace
{

// The wiring's options of the store read (json only).
StoreReadOptions WiringReadOptions(const ResponseCorrection &request, const Version4Run &v4)
{
  StoreReadOptions options;
  options.developer = request.developer;
  options.json_only = true;
  options.run = v4.run;
  return options;
}

// The store read once on the root for the lookup (json only; the entries' files read over
// the ranks: SpreadEntryFiles), with the wiring's stops.
Library ReadWiringLibrary(const ResponseCorrection &request, const Version4Run &v4,
                          const std::map<std::string, EntryFiles> &files)
{
  const StoreReadOptions options = WiringReadOptions(request, v4);
  const std::string stop = "IDENTIFICATION v2 STOP in the wiring (package P6): ";
  Library library;
  try
  {
    library = ReadLibrary(v4.store, options, files);
  }
  catch (const std::exception &e)
  {
    throw std::runtime_error(stop + "the store cannot be read: " + e.what());
  }
  if (library.index.refusal)
  {
    throw std::runtime_error(
        stop + "the store's index is refused: " + library.index.refusal->check + " (" +
        library.index.refusal->what + ")");
  }
  const std::string refused = RowsRefusedAtRead(library);
  if (!refused.empty())
  {
    throw std::runtime_error(stop + refused);
  }
  return library;
}

}  // namespace

std::string RowsRefusedAtRead(const Library &library)
{
  const auto first =
      std::find_if(library.entries.begin(), library.entries.end(),
                   [](const LibraryEntry &e) { return e.refusal.has_value(); });
  if (first == library.entries.end())
  {
    return {};
  }
  double rows = 0.0;
  for (const auto &[check, n] : library.refused)
  {
    rows += static_cast<double>(n);
  }
  return fmt::format(
      "{:.0f} rows of the checked index are refused at the read (the library "
      "is not what its index says); the first: {} {} ({})",
      rows, first->build.row.name, first->refusal->check, first->refusal->what);
}

CheckedEntries WiredCheckedEntries(const Library &library, const HandOver &handover,
                                   const std::vector<std::string> &builds,
                                   const std::filesystem::path &store,
                                   std::map<std::string, EntryFiles> &files)
{
  CheckedEntries checked;
  for (const auto &entry : library.entries)
  {
    checked.emplace(entry.build.row.name, CheckedEntryOf(entry.build));
  }
  std::set<std::string> held;  // the section pass's builds: the runs' candidates
  for (const StationRun &run : handover.runs)
  {
    for (const LookupCandidate &c : run.answer.candidates)
    {
      if (c.entry < builds.size())
      {
        held.insert(builds[c.entry]);
      }
    }
  }
  KeepEntryFiles(checked, store, held, files);
  return checked;
}

WiredLookup WireLookup(MPI_Comm comm, const ResponseCorrection &request,
                       const Version4Run &v4, const WiringRoot *root,
                       const std::filesystem::path &dir)
{
  const auto started = std::chrono::steady_clock::now();
  const HandedOwners none;
  const HandedOwners &handed = root ? root->handed : none;
  const HandedStations no_stations;
  const HandedStations &stations = root ? root->stations : no_stations;
  WiredLookup out;
  std::vector<std::string> names;  // the index's build names, on the root
  // The root reads the store and makes the lookup (a failure kept and thrown by the
  // broadcast's work below: told to every rank); the stations answered over the ranks
  // (WR-R25 (A)); the root's 3D owners and runs; the hand-over's broadcast.
  const bool on_root = Mpi::Root(comm);
  std::optional<Library> library;
  std::optional<LibraryLookup> lookup;
  std::exception_ptr unread;
  // The entries' files over the ranks first (WR-R41 (3)): the root's served rows' names (an
  // index it cannot read: none; its own read below says why).
  std::vector<std::string> rows;
  if (on_root)
  {
    try
    {
      for (const auto &row : ReadStoreIndex(v4.store, WiringReadOptions(request, v4)).rows)
      {
        if (row.served)
        {
          rows.push_back(row.name);
        }
      }
    }
    catch (...)
    {
      rows.clear();
    }
  }
  EntryFilesReadings files_spread;
  auto entry_files = SpreadEntryFiles(comm, v4.store, rows, files_spread);
  const auto files_read = std::chrono::steady_clock::now();
  // The candidates' contacts (WR-R41 (3)): those read over the ranks, each taken once; the
  // others read on the root, counted with their archives' bytes and seconds.
  std::map<std::string, SheetContacts> spread_contacts;
  std::int64_t root_reads = 0;
  std::uintmax_t root_read_bytes = 0;
  double root_read_seconds = 0.0;
  HashRefusals contacts_refused;  // the root's: contacts refused by NPZ-SHA (the line's)
  const auto noted = [&](SheetContacts c, const std::string &name)
  {
    CountContactsRefusal(contacts_refused, c, name);
    return c;
  };
  const ContactsFunction contacts = [&](const LibraryEntry &e) -> SheetContacts
  {
    if (const auto c = spread_contacts.find(e.build.row.name); c != spread_contacts.end())
    {
      SheetContacts taken = std::move(c->second);
      spread_contacts.erase(c);
      return noted(std::move(taken), e.build.row.name);
    }
    const auto t0 = std::chrono::steady_clock::now();
    std::error_code ec;
    const auto archive = v4.store / e.build.row.name / "entry.npz";
    const auto size = e.build.refusal ? 0 : std::filesystem::file_size(archive, ec);
    root_reads++, root_read_bytes += ec ? 0 : size;
    const auto lap = [&]()
    {
      root_read_seconds +=
          std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    };
    try
    {
      auto c = noted(ReadCandidateContacts(v4.store, e), e.build.row.name);
      lap();
      return c;
    }
    catch (...)
    {
      lap();
      throw;
    }
  };
  double parse_seconds = 0.0;  // the root's ReadWiringLibrary: the parse and checks
  try
  {
    if (on_root)
    {
      const auto parse_start = std::chrono::steady_clock::now();
      library.emplace(ReadWiringLibrary(request, v4, entry_files));
      parse_seconds =
          std::chrono::duration<double>(std::chrono::steady_clock::now() - parse_start)
              .count();
      for (const auto &entry : library->entries)
      {
        names.push_back(entry.build.row.name);
      }
      lookup.emplace(*library, LookupOptions{v4.run, {}}, contacts);
    }
  }
  catch (...)
  {
    unread = std::current_exception();
  }
  int read = (on_root && !unread) ? 1 : 0;
  MPI_Bcast(&read, 1, MPI_INT, 0, comm);
  const auto since = [](std::chrono::steady_clock::time_point t0)
  { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
  const auto &problems = stations.stations.problems;
  if (on_root && read == 1)
  {
    Mpi::Print(
        comm,
        "Identification v2 wiring, stage times: the store read {:.2f} s ({:d} entries; "
        "{:d} section representatives in {:d} buckets; the entries' files read over the "
        "ranks in {:.2f} s, {:d} of {:d} blocks received; the slowest block {:.2f} s on "
        "rank {:d}, the median block {:.2f} s, at most {:d} file operations a rank; the "
        "root's parse and checks of them {:.2f} s); the section lookup of {:d} "
        "stations over {:d} ranks begins\n",
        since(started), library->entries.size(), lookup->SectionEntries().size(),
        lookup->SectionBuckets(),
        std::chrono::duration<double>(files_read - started).count(), files_spread.blocks,
        Mpi::Size(comm), files_spread.slowest_seconds, files_spread.slowest_rank,
        files_spread.median_seconds, files_spread.most_operations, parse_seconds,
        problems.size(), Mpi::Size(comm));
  }
  const auto spread = std::chrono::steady_clock::now();
  StationAnswers answers;
  double slowest = 0.0, seconds_3d = 0.0;
  if (read == 1)
  {
    answers = SpreadStationAnswers(comm, on_root ? &*lookup : nullptr,
                                   on_root ? &problems : nullptr, &slowest);
  }
  if (on_root && read == 1)
  {
    const double n = std::max<double>(1.0, static_cast<double>(problems.size()));
    Mpi::Print(comm,
               "Identification v2 wiring, stage times: the section lookup {:.2f} s (the "
               "slowest rank {:.2f} s; {:d} pairs tested, {:.1f} a station; the section "
               "entries {:d} bytes to every rank)\n",
               since(spread), slowest, answers.pairs_tested,
               static_cast<double>(answers.pairs_tested) / n, answers.library_bytes);
  }
  // The candidates' contacts over the ranks (WR-R41 (3)).
  std::vector<std::pair<std::string, std::string>> offered =
      (on_root && read == 1) ? OfferedContactBuilds(*library, *lookup, entry_files)
                             : std::vector<std::pair<std::string, std::string>>();
  const auto contacts_started = std::chrono::steady_clock::now();
  int contact_blocks = 0;
  if (read == 1)
  {
    spread_contacts = SpreadSheetContacts(comm, v4.store, offered, contact_blocks);
  }
  const double contacts_seconds = since(contacts_started);
  const std::size_t contacts_spread = spread_contacts.size(),
                    contacts_offered = offered.size();
  offered.clear();
  double find3d_seconds = 0.0;
  FindersRead3D finders_read;  // the owners' finders read on other ranks (the root's)
  // The root's spread for the owners' reading pairs (identificationv2spread.hpp): the
  // other ranks answer its blocks until its end, which the root's work reaches on every
  // path (the spread's destructor on an exception) before the hand-over's broadcast.
  if (!on_root)
  {
    RootSpread(comm).Finish();
  }
  out.handover = BroadcastHandOver(
      comm,
      [&]() -> HandOver
      {
        RootSpread pairs_spread(comm);
        if (unread)
        {
          std::rethrow_exception(unread);
        }
        const auto run = std::chrono::steady_clock::now();
        const PlaneMetalFunction metal =
            root ? SheetMetalFunction(root->handed, root->sheets, root->to_um, root->R)
                 : PlaneMetalFunction([](std::int64_t, int, const std::array<double, 2> &)
                                      { return PlaneMetal{}; });
        const std::span<const owners::KeptChain> chains =
            root ? std::span<const owners::KeptChain>(root->chains)
                 : std::span<const owners::KeptChain>();
        CheckSectionFrames(*library, stations, answers);
        auto h = LookupRun(*lookup, v4.run, handed.owners, handed.spans, metal,
                           stations.stations, chains, std::move(answers), &find3d_seconds,
                           &pairs_spread, &finders_read);
        pairs_spread.Finish();
        seconds_3d = since(run);
        return h;
      },
      ReadHandOverPolicy(request, request.preflight_only));
  const std::string memory = ServingMemoryWords(comm);  // collective (WR-R41 (4))
  Mpi::Print(comm,
             "Identification v2 wiring, stage times: the 3D lookup of {:d} owners and the "
             "runs {:.2f} s (on the root; the contacts of {:d} of {:d} offered 3D entries "
             "read over the ranks in {:.2f} s, {:d} of {:d} blocks received; the owners' "
             "Find3D {:.2f} s, the finders of {:d} owners ({:d} readings) read on other "
             "ranks, the contacts read on the root among them {:.2f} s: {:d} "
             "reads, {:d} bytes of archives; {:d} WEDGE nodes{}); {}\n",
             handed.owners.size(), seconds_3d, contacts_spread, contacts_offered,
             contacts_seconds, contact_blocks, Mpi::Size(comm), find3d_seconds,
             finders_read.owners, finders_read.readings, root_read_seconds, root_reads,
             root_read_bytes,
             Mpi::Root(comm) ? out.handover.Whole().wedge.size() : std::size_t{0},
             ContactsChangedWords(contacts_refused), memory);
  out.owner_row = BroadcastOwnerRows(comm, handed.owner_row);
  if (out.owner_row.size() != out.handover.OwnerCount())
  {
    throw std::logic_error("the wiring: the owners' rows are not one a hand-over owner");
  }
  // The build names stay on the root (ruling WR-R75, MAJOR-3): the root's serving plan
  // alone reads them.
  out.builds = std::move(names);
  // The files of the builds the hand-over's runs name kept on the root for the section pass
  // (no rank opens their entry.json there); the store read's other files go with it.
  std::string files_stop;
  if (Mpi::Root(comm))
  {
    try
    {
      out.checked = WiredCheckedEntries(*library, out.handover.Whole(), out.builds,
                                        v4.store, entry_files);
    }
    catch (const std::exception &e)
    {
      files_stop = "IDENTIFICATION v2 STOP in the wiring (package P6): the files of the "
                   "section pass's builds cannot be kept: " +
                   std::string(e.what());
    }
  }
  StopOnRootText(comm, files_stop);
  std::int64_t bytes =
      Mpi::Root(comm) ? static_cast<std::int64_t>(PackHandOver(out.handover.Whole()).size())
                      : 0;
  MPI_Bcast(&bytes, 1, MPI_INT64_T, 0, comm);
  out.handover_bytes = static_cast<std::size_t>(bytes);
  EnsureDirectory(dir / "handover", comm);
  // The dump's arrays are made on the root alone (it writes them); a stop there is told on
  // every rank.
  std::string dump_stop;
  if (Mpi::Root(comm))
  {
    try
    {
      const HandOver &h = out.handover.Whole();
      auto files = HandOverDumpFiles(h);
      files.merge(WiringDumpFiles(h, handed));
      WriteEdgeStageDump(dir / "handover", files);
      const double seconds =
          std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
      Mpi::Print(comm, "{}", WiringLine(handed, stations, h, files.size(), seconds));
    }
    catch (const std::exception &e)
    {
      dump_stop =
          std::string("IDENTIFICATION v2 STOP in the hand-over's dump: ") + e.what();
    }
  }
  StopOnRootText(comm, dump_stop);
  return out;
}

}  // namespace palace::identv2
