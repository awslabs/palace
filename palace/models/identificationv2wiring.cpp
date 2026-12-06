// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2wiring.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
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
#include "models/identificationv2split.hpp"
#include "models/identificationv2splitstage.hpp"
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

// The length an owner holds (pm): its spans on P1's kept arclength (a whole loop its
// chain's length; a span across a loop's start L - xi0 + xi1), times the mesh unit in um;
// rint, formed in double and tested against its type.
std::int64_t OwnedLengthPm(const split::OwnerList &list, std::size_t row,
                           std::span<const owners::KeptChain> chains, double to_um)
{
  const bool whole = (list.flags.at(row) & split::kOwnerWholeLoop) != 0;
  double length = 0.0;
  for (auto k = list.span_off.at(row); k < list.span_off.at(row + 1); k++)
  {
    const auto &chain = chains[static_cast<std::size_t>(list.span_chain.at(k))];
    const double xi0 = list.span_xi0.at(k), xi1 = list.span_xi1.at(k);
    length += whole ? chain.length : (xi0 <= xi1 ? xi1 - xi0 : chain.length - xi0 + xi1);
  }
  const double pm = std::rint(length * to_um * 1e6);
  if (!(pm >= 0.0 && pm < 0x1p62))
  {
    throw std::logic_error("the wiring: an owned length outside an int64 of pm");
  }
  return static_cast<std::int64_t>(pm);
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
  return p;
}

std::string_view NotHandedWord(NotHanded cause)
{
  static constexpr std::array<std::string_view, kNotHandedCount> words = {
      "STATION-CHECK", "LOOP-KIND",      "S-DEGENERATE",
      "DOMAIN",        "NO-SUB-CLUSTER", "CONTENT (no lookup reason yet)"};
  return words.at(static_cast<std::size_t>(cause));
}

HandedOwners HandedOwnersOf(const SplitStageInput &split_input,
                            const SplitStageResult &split,
                            const PreflightStageResult &preflight, const ClaimSet &claims,
                            std::span<const owners::KeptChain> chains)
{
  const split::OwnerList &list = split.owners.list;
  const SplitStageInput &sp = split_input;
  const std::size_t n = list.tier.size();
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
    const std::array<std::pair<std::int8_t, NotHanded>, 5> raw = {
        {{static_cast<std::int8_t>(OwnerOutcome::kStationCheck), NotHanded::kStationCheck},
         {static_cast<std::int8_t>(OwnerOutcome::kLoopKind), NotHanded::kLoopKind},
         {static_cast<std::int8_t>(OwnerOutcome::kDegenerateS), NotHanded::kDegenerateS},
         {static_cast<std::int8_t>(OwnerOutcome::kDomain), NotHanded::kDomain},
         {kFateNoSubCluster, NotHanded::kNoSubCluster}}};
    const auto r = std::find_if(raw.begin(), raw.end(),
                                [fate](const auto &x) { return x.first == fate; });
    if (r != raw.end())
    {
      h.not_handed[static_cast<std::size_t>(r->second)]++;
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
        S = p.S_um;
        h.formed++;
      }
    }
    o.length_pm = OwnedLengthPm(list, row, chains, sp.to_um);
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
      // x = (x_u - O_p) M_p^T: M_p (row-major) is orthogonal, its inverse its transpose.
      const auto &O = c.placed.origin;
      const auto &M = c.placed.frame;
      for (const auto &polyline : handed.S_um[o])
      {
        for (const auto &p : polyline)
        {
          const double d0 = p[0] - O[0], d1 = p[1] - O[1];
          xy.push_back(d0 * M[0] + d1 * M[1]);
          xy.push_back(d0 * M[2] + d1 * M[3]);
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

std::string WiringLine(const HandedOwners &handed, const HandOver &handover,
                       std::size_t files, double seconds)
{
  const auto &nh = handed.not_handed;
  return fmt::format(
      "IDENTIFICATION v2: the wiring (package P6): owners of tiers 2, 3 and 5 {:d}: handed "
      "{:d} (formed {:d}, TRUNC-COND {:d}, OWN-COUNT {:d}, SHEET-SIDE {:d}), not handed "
      "(RAW) STATION-CHECK {:d}, LOOP-KIND {:d}, S-DEGENERATE {:d}, DOMAIN {:d}, "
      "NO-SUB-CLUSTER {:d}; tier 4: {} {:d}; stations: not handed yet; the lookup: {}; "
      "written: {:d} files of the hand-over's dump; nothing applied; {:.3f} s\n",
      handed.rows, handed.owners.size(), handed.formed, handed.trunc_cond, handed.own_count,
      handed.sheet_side, nh[0], nh[1], nh[2], nh[3], nh[4],
      NotHandedWord(NotHanded::kContent), nh[5], handover.summary, files, seconds);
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
                        const SplitStageResult &split, PreflightStageResult &&preflight)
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
  w.sheets = std::move(preflight.sheets);
  w.to_um = split_input.to_um;
  w.R = split_input.params.R;
  return w;
}

void WireLookup(MPI_Comm comm, const ResponseCorrection &request, const Version4Run &v4,
                const WiringRoot *root, const std::filesystem::path &dir)
{
  const auto started = std::chrono::steady_clock::now();
  const HandedOwners none;
  const HandedOwners &handed = root ? root->handed : none;
  const HandOver h = BroadcastHandOver(
      comm,
      [&]() -> HandOver
      {
        StoreReadOptions options;
        options.developer = request.developer;
        options.json_only = true;
        options.run = v4.run;
        const std::string stop = "IDENTIFICATION v2 STOP in the wiring (package P6): ";
        Library library;
        try
        {
          library = ReadLibrary(v4.store, options);
        }
        catch (const std::exception &e)
        {
          throw std::runtime_error(stop + "the store cannot be read: " + e.what());
        }
        if (library.index.refusal)
        {
          throw std::runtime_error(
              stop + "the store's index is refused: " + library.index.refusal->check +
              " (" + library.index.refusal->what + ")");
        }
        LibraryLookup lookup(library, LookupOptions{v4.run, {}}, [&](const LibraryEntry &e)
                             { return ReadCandidateContacts(v4.store, e); });
        const PlaneMetalFunction metal =
            root ? SheetMetalFunction(root->handed, root->sheets, root->to_um, root->R)
                 : PlaneMetalFunction([](std::int64_t, int, const std::array<double, 2> &)
                                      { return PlaneMetal{}; });
        const std::span<const owners::KeptChain> chains =
            root ? std::span<const owners::KeptChain>(root->chains)
                 : std::span<const owners::KeptChain>();
        return LookupRun(lookup, v4.run, handed.owners, handed.spans, metal,
                         LookupStations{}, chains);
      },
      ReadHandOverPolicy(request, request.preflight_only));
  auto files = HandOverDumpFiles(h);
  EnsureDirectory(dir / "handover", comm);
  if (Mpi::Root(comm))
  {
    files.merge(WiringDumpFiles(h, handed));
    WriteEdgeStageDump(dir / "handover", files);
    const double seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
    Mpi::Print(comm, "{}", WiringLine(handed, h, files.size(), seconds));
  }
  MFEM_VERIFY(request.preflight_only, kVersion4NotAppliedStop);
}

}  // namespace palace::identv2
