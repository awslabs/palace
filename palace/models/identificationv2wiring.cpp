// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2wiring.hpp"

#include <algorithm>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstring>
#include <exception>
#include <limits>
#include <map>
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

HandedStations StationsHandedOf(const DeviceStageResult &device,
                                const SplitStageInput &split_input,
                                const SplitStageResult &split,
                                const PreflightStageResult &preflight,
                                const LibraryProcess &process, const StationFacts &facts,
                                const std::map<std::int32_t, NotHanded> &side_stretch)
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
    // The SMP's text is read by nobody here (the cause, the problem, the weight and the
    // side are); the run's one process block is checked at the first station reaching it.
    StationSmp smp = StationSmpOf(in, k, side, false, &process_checked);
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

LibraryProcess Version4Process(const ResponseCorrection &request, double length_scale)
{
  StoreReadOptions options;
  options.developer = request.developer;
  const StoreIndex index =
      ReadStoreIndex(std::filesystem::path(request.library).parent_path(), options);
  return index.refusal ? LibraryProcess{} : ProcessOfStoreIndex(index.fields, length_scale);
}

WiringRoot WiringRootOf(const EdgeClassification &classification, const ChainSet &chains,
                        const DeviceStageResult &device, const SplitStageInput &split_input,
                        const SplitStageResult &split, PreflightStageResult &&preflight,
                        const LibraryProcess &process, const StationFacts &facts)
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
                                w.handed.side_stretch);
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
                                                   int &blocks)
{
  constexpr int kTag = 7926;  // the store read's point-to-point messages
  const std::vector<std::string> names = BroadcastNames(comm, root);
  const int P = Mpi::Size(comm), me = Mpi::Rank(comm);
  const auto lo = [&](int r)
  { return static_cast<std::size_t>(static_cast<std::int64_t>(names.size()) * r / P); };
  std::string out;  // per name: flags (json, npz, npz_unknown), the json's size, its bytes
  try
  {
    for (auto k = lo(me); k < lo(me + 1); k++)
    {
      const EntryFiles f = ReadEntryFiles(store, names[k]);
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
    blocks++;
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
  int blocks = 0;
  const auto entry_files = SpreadEntryFiles(comm, v4.store, rows, blocks);
  const auto files_read = std::chrono::steady_clock::now();
  // The candidates' contacts (WR-R41 (3)): those read over the ranks, each taken once; the
  // others read on the root, counted with their archives' bytes and seconds.
  std::map<std::string, SheetContacts> spread_contacts;
  std::int64_t root_reads = 0;
  std::uintmax_t root_read_bytes = 0;
  double root_read_seconds = 0.0;
  const ContactsFunction contacts = [&](const LibraryEntry &e) -> SheetContacts
  {
    if (const auto c = spread_contacts.find(e.build.row.name); c != spread_contacts.end())
    {
      SheetContacts taken = std::move(c->second);
      spread_contacts.erase(c);
      return taken;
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
      auto c = ReadCandidateContacts(v4.store, e);
      lap();
      return c;
    }
    catch (...)
    {
      lap();
      throw;
    }
  };
  try
  {
    if (on_root)
    {
      library.emplace(ReadWiringLibrary(request, v4, entry_files));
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
        "ranks in {:.2f} s, {:d} of {:d} blocks received); the section lookup of {:d} "
        "stations over {:d} ranks begins\n",
        since(started), library->entries.size(), lookup->SectionEntries().size(),
        lookup->SectionBuckets(),
        std::chrono::duration<double>(files_read - started).count(), blocks,
        Mpi::Size(comm), problems.size(), Mpi::Size(comm));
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
                           &pairs_spread);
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
             "Find3D {:.2f} s, the contacts read on the root among them {:.2f} s: {:d} "
             "reads, {:d} bytes of archives; {:d} WEDGE nodes); {}\n",
             handed.owners.size(), seconds_3d, contacts_spread, contacts_offered,
             contacts_seconds, contact_blocks, Mpi::Size(comm), find3d_seconds,
             root_read_seconds, root_reads, root_read_bytes, out.handover.wedge.size(),
             memory);
  const HandOver &h = out.handover;
  out.owner_row = BroadcastOwnerRows(comm, handed.owner_row);
  if (out.owner_row.size() != h.owners.size())
  {
    throw std::logic_error("the wiring: the owners' rows are not one a hand-over owner");
  }
  // The build names stay on the root (ruling WR-R75, MAJOR-3): the root's serving plan
  // alone reads them.
  out.builds = std::move(names);
  std::int64_t bytes =
      Mpi::Root(comm) ? static_cast<std::int64_t>(PackHandOver(h).size()) : 0;
  MPI_Bcast(&bytes, 1, MPI_INT64_T, 0, comm);
  out.handover_bytes = static_cast<std::size_t>(bytes);
  auto files = HandOverDumpFiles(h);
  EnsureDirectory(dir / "handover", comm);
  if (Mpi::Root(comm))
  {
    files.merge(WiringDumpFiles(h, handed));
    WriteEdgeStageDump(dir / "handover", files);
    const double seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
    Mpi::Print(comm, "{}", WiringLine(handed, stations, h, files.size(), seconds));
  }
  return out;
}

}  // namespace palace::identv2
