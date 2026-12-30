// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// PACKAGE P3's STAGE (design note 12; rulings P3-R24 (C), P3-R25): the provider map of
// every chain the statement read, on the root after P2's statement, and its dump files.

#include <algorithm>
#include <chrono>
#include <cstring>
#include <fmt/format.h>
#include <mfem.hpp>
#include <nlohmann/json.hpp>
#include "models/identificationv2armtable.hpp"
#include "models/identificationv2provider.hpp"
#include "models/identificationv2statement.hpp"
#include "utils/npyarray.hpp"

namespace palace::identv2
{

namespace
{

// One array as a .npy file: the values' bytes as they are (a little-endian host) under
// NumPy's own header (palace::npy; the form of P2's dump).
template <typename T>
std::string Npy(const char *descr, std::vector<std::size_t> shape, const std::vector<T> &v)
{
  npy::NpyArray array{descr, false, std::move(shape),
                      std::string(v.size() * sizeof(T), '\0')};
  if (!v.empty())
  {
    std::memcpy(array.data.data(), v.data(), array.data.size());
  }
  return npy::FormatNpy(array);
}

using DumpNames = std::map<std::string, std::vector<std::string>>;
using DumpFiles = std::map<std::string, std::string>;

// The index of name in its list, appended at its first use (chain order, then row order).
std::int32_t NameIndex(std::vector<std::string> &names, const std::string &name)
{
  const auto it = std::find(names.begin(), names.end(), name);
  if (it != names.end())
  {
    return static_cast<std::int32_t>(it - names.begin());
  }
  names.push_back(name);
  return static_cast<std::int32_t>(names.size() - 1);
}

// Per chain its pieces (a, b; prov; member), as CSR rows.
void PieceColumns(const ProviderStageResult &r, DumpFiles &f)
{
  std::vector<std::int64_t> at{0};
  std::vector<double> ab;
  std::vector<std::int8_t> prov;
  std::vector<std::int32_t> member;
  for (const ProviderMap *m : r.maps.map)
  {
    for (const ProviderPiece &p : m->pieces)
    {
      ab.insert(ab.end(), {p.a, p.b});
      prov.push_back(static_cast<std::int8_t>(p.prov));
      member.push_back(p.member);
    }
    at.push_back(static_cast<std::int64_t>(prov.size()));
  }
  f["provider_chain_pieces.npy"] = Npy("<i8", {at.size()}, at);
  f["provider_piece_ab.npy"] = Npy("<f8", {prov.size(), 2}, ab);
  f["provider_piece_prov.npy"] = Npy("|i1", {prov.size()}, prov);
  f["provider_piece_member.npy"] = Npy("<i4", {prov.size()}, member);
}

// Per chain its arm records, one per member of the map's members (none for a loop window).
void ArmColumns(const ProviderStageResult &r, DumpNames &names, DumpFiles &f)
{
  std::vector<std::int64_t> at{0}, member;
  std::vector<double> g;
  std::vector<std::int32_t> cls;
  std::vector<std::uint8_t> flags;
  std::vector<std::int8_t> open_tail;
  for (const ProviderMap *m : r.maps.map)
  {
    for (std::size_t k = 0; k < m->arms.size(); k++)
    {
      const ArmRecord &a = m->arms[k];
      member.push_back(static_cast<std::int64_t>(m->members[k]));
      g.insert(g.end(), {a.ga, a.gb, a.mL, a.mR, a.tL, a.tR});
      cls.push_back(a.cls ? NameIndex(names["arm_cls"], *a.cls) : -1);
      flags.insert(flags.end(), {a.unmeas, a.near, a.envelope, m->mesh_dependent[k]});
      open_tail.push_back(a.open_tail ? static_cast<std::int8_t>(*a.open_tail) : -1);
    }
    at.push_back(static_cast<std::int64_t>(member.size()));
  }
  const std::size_t M = member.size();
  f["provider_chain_arms.npy"] = Npy("<i8", {at.size()}, at);
  f["provider_arm_member.npy"] = Npy("<i8", {M}, member);
  f["provider_arm_g.npy"] = Npy("<f8", {M, 6}, g);
  f["provider_arm_cls.npy"] = Npy("<i4", {M}, cls);
  f["provider_arm_flags.npy"] = Npy("|u1", {M, 4}, flags);
  f["provider_arm_open_tail.npy"] = Npy("|i1", {M}, open_tail);
}

// Per chain its bands with their sources, its tails and its offset intervals, as CSR rows.
void BandTailOffsetColumns(const ProviderStageResult &r, DumpNames &names, DumpFiles &f)
{
  std::vector<std::int64_t> band_at{0}, tail_at{0}, offset_at{0};
  std::vector<double> band, tail, offset;
  std::vector<std::int32_t> band_src, tail_cls, tail_member, offset_cls;
  std::vector<std::uint8_t> offset_band;
  for (const ProviderMap *m : r.maps.map)
  {
    for (std::size_t i = 0; i < m->pb.size(); i++)
    {
      band.insert(band.end(), {m->pb[i][0], m->pb[i][1]});
      band_src.push_back(NameIndex(names["band_src"], m->pb_src[i]));
    }
    for (const ProviderTail &t : m->tails)
    {
      tail.insert(tail.end(), {t.a, t.b, t.x, t.side});
      tail_cls.push_back(NameIndex(names["tail_cls"], t.cls));
      tail_member.push_back(t.member);
    }
    for (const OffsetInterval &o : m->offsets)
    {
      offset.insert(offset.end(), {o.a, o.b, o.xe});
      offset_cls.push_back(NameIndex(names["offset_cls"], o.cls));
      offset_band.push_back(o.band);
    }
    band_at.push_back(static_cast<std::int64_t>(band_src.size()));
    tail_at.push_back(static_cast<std::int64_t>(tail_cls.size()));
    offset_at.push_back(static_cast<std::int64_t>(offset_cls.size()));
  }
  const std::size_t B = band_src.size(), T = tail_cls.size(), O = offset_cls.size();
  f["provider_chain_bands.npy"] = Npy("<i8", {band_at.size()}, band_at);
  f["provider_band_ab.npy"] = Npy("<f8", {B, 2}, band);
  f["provider_band_src.npy"] = Npy("<i4", {B}, band_src);
  f["provider_chain_tails.npy"] = Npy("<i8", {tail_at.size()}, tail_at);
  f["provider_tail.npy"] = Npy("<f8", {T, 4}, tail);
  f["provider_tail_cls.npy"] = Npy("<i4", {T}, tail_cls);
  f["provider_tail_member.npy"] = Npy("<i4", {T}, tail_member);
  f["provider_chain_offsets.npy"] = Npy("<i8", {offset_at.size()}, offset_at);
  f["provider_offset.npy"] = Npy("<f8", {O, 3}, offset);
  f["provider_offset_cls.npy"] = Npy("<i4", {O}, offset_cls);
  f["provider_offset_band.npy"] = Npy("|b1", {O}, offset_band);
}

// A point's class name as its index in names (-1: none, the empty name).
std::int32_t ClassIndex(std::vector<std::string> &names, const std::string &name)
{
  return name.empty() ? -1 : NameIndex(names, name);
}

// Per point of P2's dump (chain order) ReadProvider's fields, the status letter and label.
void PointColumns(const ProviderStageResult &r, DumpNames &names, DumpFiles &f)
{
  std::vector<std::int8_t> prov;
  std::vector<double> prov_c;
  std::vector<std::int32_t> hits, tail_cls, ctx_cls, label;
  std::vector<std::uint8_t> band, tail, unm, ctx, dom, dep;
  std::vector<char> letter;
  for (std::size_t k = 0; k < r.readings.size(); k++)
  {
    const ProviderReading &o = r.readings[k];
    const PointStatus &st = r.status[k];
    for (std::size_t i = 0; i < o.prov.size(); i++)
    {
      prov.push_back(o.prov[i]), prov_c.push_back(o.prov_c[i]),
          hits.push_back(o.prov_hits[i]);
      band.push_back(o.prov_band[i]), tail.push_back(o.tail12[i]),
          unm.push_back(o.arm_unm[i]);
      ctx.push_back(o.ctx12[i]), dom.push_back(o.ctx12_dom[i]),
          dep.push_back(o.mesh_dep[i]);
      tail_cls.push_back(ClassIndex(names["tail12_cls"], o.tail12_cls[i]));
      ctx_cls.push_back(ClassIndex(names["ctx12_cls"], o.ctx12_cls[i]));
      const auto j = static_cast<std::size_t>(st.label[i]);
      const std::size_t n = names["status_label"].size();
      label.push_back(NameIndex(names["status_label"], st.labels[j]));
      if (names["status_label"].size() > n)
      {
        names["status_letter"].push_back(std::string(1, st.letter[j]));
        names["status_word"].push_back(st.status[j]);
      }
      letter.push_back(st.letter[j]);
    }
  }
  const std::size_t N = prov.size();
  f["provider_prov.npy"] = Npy("|i1", {N}, prov);
  f["provider_prov_c.npy"] = Npy("<f8", {N}, prov_c);
  f["provider_prov_hits.npy"] = Npy("<i4", {N}, hits);
  f["provider_prov_band.npy"] = Npy("|b1", {N}, band);
  f["provider_tail12.npy"] = Npy("|b1", {N}, tail);
  f["provider_tail12_cls.npy"] = Npy("<i4", {N}, tail_cls);
  f["provider_arm_unm.npy"] = Npy("|b1", {N}, unm);
  f["provider_ctx12.npy"] = Npy("|b1", {N}, ctx);
  f["provider_ctx12_cls.npy"] = Npy("<i4", {N}, ctx_cls);
  f["provider_ctx12_dom.npy"] = Npy("|b1", {N}, dom);
  f["provider_mesh_dep.npy"] = Npy("|b1", {N}, dep);
  f["provider_status.npy"] = Npy("|S1", {N}, letter);
  f["provider_status_label.npy"] = Npy("<i4", {N}, label);
}

}  // namespace

StatementCalls ProviderStageCalls()
{
  StatementCalls calls;
  calls.read = Read;
  calls.section_stretches = SectionStretches;
  calls.arc_length_of = ArcLengthOf;
  calls.read_bands = ReadBandsOf;
  calls.read_with_bands = ReadWithBands;
  return calls;
}

namespace
{

// Whether call holds the function pointer function (a lambda or another function: no).
template <typename Signature, typename Function>
bool Holds(const std::function<Signature> &call, Function *function)
{
  const auto *target = call.template target<Function *>();
  return target != nullptr && *target == function;
}

}  // namespace

bool IsProviderStageCalls(const StatementCalls &calls)
{
  return Holds(calls.read, &Read) && Holds(calls.section_stretches, &SectionStretches) &&
         Holds(calls.arc_length_of, &ArcLengthOf) &&
         Holds(calls.read_bands, &ReadBandsOf) &&
         Holds(calls.read_with_bands, &ReadWithBands);
}

ProviderStageResult RunProviderStage(const StatementStageResult &st,
                                     std::span<const std::vector<double>> raw,
                                     std::span<const StatementDumpPoints> points,
                                     const ArmTable &table, const RootSpread *spread)
{
  const auto started = std::chrono::steady_clock::now();
  const Guard guard(st.X);
  const StatementCalls calls = ProviderStageCalls();
  std::vector<MapChain> chains;
  for (const StatementChainResult &c : st.chains)
  {
    chains.push_back({&guard, &c.reading, &calls});
  }
  ProviderStageResult out;
  out.layers = LayersOf(guard, raw);
  // The guard above has no sink and the calls are ProviderStageCalls: the two conditions
  // of the uncertain corners' spread (UncertainCornersSpread; checked in MapLayer).
  out.maps = MapByLayer(chains, out.layers, FramePlaceOf(st.chains), table, CtxPrune::kGrid,
                        spread);
  for (std::size_t k = 0; k < st.chains.size(); k++)
  {
    const ChainReading &reading = st.chains[k].reading;
    const std::vector<double> &q = points[k].s;
    out.readings.push_back(
        ReadProvider(guard, reading, *out.maps.map[k], q, calls, out.maps.context[k]));
    out.status.push_back(
        StatusOf(guard, reading, *out.maps.map[k], q, out.readings.back(), table, calls));
  }
  out.seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
  return out;
}

std::map<std::string, std::string> ProviderDumpFiles(const ProviderStageResult &stage,
                                                     double X, const ArmTable &table)
{
  DumpNames names;
  for (const char *list : {"arm_cls", "band_src", "tail_cls", "offset_cls", "tail12_cls",
                           "ctx12_cls", "status_label", "status_letter", "status_word"})
  {
    names[list];
  }
  DumpFiles f;
  const std::vector<std::int32_t> layer(stage.layers.layer.begin(),
                                        stage.layers.layer.end());
  f["provider_chain_layer.npy"] = Npy("<i4", {layer.size()}, layer);
  f["provider_chain_zlo.npy"] = Npy("<f8", {stage.layers.zlo.size()}, stage.layers.zlo);
  PieceColumns(stage, f);
  ArmColumns(stage, names, f);
  BandTailOffsetColumns(stage, names, f);
  PointColumns(stage, names, f);
  nlohmann::json manifest;
  manifest["ArmTable"] = ArmTableStampLine(table);
  manifest["X"] = X;
  manifest["Layers"] = LayerLine(stage.layers);
  manifest["Prune"] = "grid";
  manifest["Names"] = names;
  manifest["Run"] = {{"Seconds", stage.seconds},
                     {"RootProcessHighWaterMarkBefore", stage.high_water_before},
                     {"RootProcessHighWaterMarkAfter", stage.high_water_after}};
  f["provider.json"] = manifest.dump(2) + "\n";
  MFEM_VERIFY(f.size() == kProviderDumpFileNames.size() &&
                  std::all_of(kProviderDumpFileNames.begin(), kProviderDumpFileNames.end(),
                              [&](std::string_view name)
                              { return f.count(std::string(name)); }),
              "IDENTIFICATION v2: the provider map's dump files are not its list's");
  return f;
}

std::string ProviderStageLine(const ProviderStageResult &stage)
{
  std::array<std::size_t, 4> prov{};
  std::map<char, std::size_t> letters;
  std::size_t points = 0;
  for (std::size_t k = 0; k < stage.readings.size(); k++)
  {
    for (std::size_t i = 0; i < stage.readings[k].prov.size(); i++, points++)
    {
      prov[static_cast<std::size_t>(stage.readings[k].prov[i]) % 4]++;
      letters[stage.status[k].letter[static_cast<std::size_t>(stage.status[k].label[i])]]++;
    }
  }
  std::string status;
  for (const auto &[letter, n] : letters)
  {
    status += fmt::format("{}{} {}", status.empty() ? "" : ", ", letter, n);
  }
  return fmt::format("identification v2: provider map: {} chains, {} points read at P2's "
                     "dump points: prov 0 / 1 / 2 / 3 = {} / {} / {} / {}; status {}; "
                     "{:.3f} s on the root",
                     stage.readings.size(), points, prov[0], prov[1], prov[2], prov[3],
                     status.empty() ? "none" : status, stage.seconds);
}

}  // namespace palace::identv2
