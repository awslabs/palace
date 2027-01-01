// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2readingpack.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <optional>
#include <span>
#include <stdexcept>
#include <string_view>
#include <type_traits>
#include <vector>
#include "models/identificationv2guard.hpp"

namespace palace::identv2
{

namespace
{

// Each Put names EVERY member of its type by a structured binding: a member added to the
// type fails to compile here, so the packed form cannot fall behind the type.

template <class T>
void PutOptional(SpreadWriter &w, const std::optional<T> &v)
{
  w.Put<std::uint8_t>(v ? 1 : 0);
  w.Put(v ? *v : T{});
}

template <class T>
std::optional<T> GetOptional(SpreadReader &in)
{
  const bool has = in.Get<std::uint8_t>() != 0;
  const T v = in.Get<T>();
  return has ? std::optional<T>(v) : std::nullopt;
}

template <class T, class PutOne>
void PutEach(SpreadWriter &w, const std::vector<T> &v, PutOne put)
{
  w.Put<std::uint64_t>(v.size());
  for (const T &x : v)
  {
    put(w, x);
  }
}

template <class T, class GetOne>
std::vector<T> GetEach(SpreadReader &in, GetOne get)
{
  const auto n = in.Get<std::uint64_t>();
  in.Need(n);  // an element holds at least a byte
  std::vector<T> v;
  v.reserve(n);
  for (std::uint64_t i = 0; i < n; i++)
  {
    v.push_back(get(in));
  }
  return v;
}

void Put(SpreadWriter &w, const VertexGroup &g)
{
  const auto &[idx, a, b, sign, soft] = g;
  w.PutVector(idx), w.Put(a), w.Put(b), w.Put(sign), w.Put(soft);
}

VertexGroup GetVertexGroup(SpreadReader &in)
{
  VertexGroup g;
  auto &[idx, a, b, sign, soft] = g;
  idx = in.Vector<std::size_t>();
  a = in.Get<double>(), b = in.Get<double>(), sign = in.Get<double>();
  soft = in.Get<bool>();
  return g;
}

void Put(SpreadWriter &w, const SharpGroup &g)
{
  const auto &[lo, hi, idx, sign, peak, tot, F_pk, F_tot] = g;
  w.Put(lo), w.Put(hi), w.PutVector(idx), w.Put(sign), w.Put(peak), w.Put(tot);
  PutOptional(w, F_pk), PutOptional(w, F_tot);
}

SharpGroup GetSharpGroup(SpreadReader &in)
{
  SharpGroup g;
  auto &[lo, hi, idx, sign, peak, tot, F_pk, F_tot] = g;
  lo = in.Get<double>(), hi = in.Get<double>();
  idx = in.Vector<std::size_t>();
  sign = in.Get<double>(), peak = in.Get<double>(), tot = in.Get<double>();
  F_pk = GetOptional<double>(in), F_tot = GetOptional<double>(in);
  return g;
}

void Put(SpreadWriter &w, const Core &c)
{
  const auto &[a, b, cmax] = c;
  w.Put(a), w.Put(b), w.Put(cmax);
}

Core GetCore(SpreadReader &in)
{
  Core c;
  auto &[a, b, cmax] = c;
  a = in.Get<double>(), b = in.Get<double>(), cmax = in.Get<double>();
  return c;
}

void Put(SpreadWriter &w, const ConcRun &r)
{
  const auto &[cores, full, i0, i1, gaps_c, F_cores, F_gaps, jn_in, jn_out] = r;
  PutEach(w, cores, [](SpreadWriter &to, const Core &c) { Put(to, c); });
  w.Put(full), w.Put(i0), w.Put(i1);
  w.PutVector(gaps_c), w.PutVector(F_cores), w.PutVector(F_gaps);
  w.Put(jn_in), w.Put(jn_out);
}

ConcRun GetConcRun(SpreadReader &in)
{
  ConcRun r;
  auto &[cores, full, i0, i1, gaps_c, F_cores, F_gaps, jn_in, jn_out] = r;
  cores = GetEach<Core>(in, GetCore);
  full = in.Get<bool>(), i0 = in.Get<std::size_t>(), i1 = in.Get<std::size_t>();
  gaps_c = in.Vector<double>(), F_cores = in.Vector<double>();
  F_gaps = in.Vector<double>();
  jn_in = in.Get<bool>(), jn_out = in.Get<bool>();
  return r;
}

void Put(SpreadWriter &w, const ChordRecord &r)
{
  const auto &[sag, b, joint] = r;
  w.PutVector(sag), w.PutVector(b), w.PutVector(joint);
}

ChordRecord GetChordRecord(SpreadReader &in)
{
  ChordRecord r;
  auto &[sag, b, joint] = r;
  sag = in.Vector<double>(), b = in.Vector<double>(), joint = in.Vector<double>();
  return r;
}

void Put(SpreadWriter &w, const ReadingAtoms &t)
{
  const auto &[null, m_in, P, s, c, T, phi, closed, keep_map, folds, short_chords, Fi, Fo,
               Fn, st, groups, gV, PhiV, FPhiV, iso, chain_pts, vband_pts, chain_g, hulls,
               isV, isV_rec, phiD, wA, C, F_C, F_Cmax, hi, lo, runs, record_c, record] = t;
  w.Put(null), w.Put(m_in), w.PutVector(P), w.PutVector(s), w.PutVector(c), w.Put(T);
  w.PutVector(phi), w.Put(closed);
  w.Put<std::uint8_t>(keep_map ? 1 : 0);
  w.PutVector(keep_map ? *keep_map : std::vector<std::size_t>());
  w.PutVector(folds), w.Put(short_chords);
  w.PutVector(Fi), w.PutVector(Fo), w.PutVector(Fn), w.PutVector(st);
  PutEach(w, groups, [](SpreadWriter &to, const VertexGroup &g) { Put(to, g); });
  w.PutVector(gV), w.PutVector(PhiV), w.PutVector(FPhiV);
  PutEach(w, iso, [](SpreadWriter &to, const VertexGroup &g) { Put(to, g); });
  w.PutVector(chain_pts), w.PutVector(vband_pts);
  PutEach(w, chain_g, [](SpreadWriter &to, const SharpGroup &g) { Put(to, g); });
  w.PutVector(hulls), w.PutVector(isV), w.PutVector(isV_rec);
  w.PutVector(phiD), w.PutVector(wA), w.PutVector(C), w.PutVector(F_C), w.Put(F_Cmax);
  w.PutVector(hi), w.PutVector(lo);
  PutEach(w, runs, [](SpreadWriter &to, const ConcRun &r) { Put(to, r); });
  Put(w, record_c), Put(w, record);
}

ReadingAtoms GetReadingAtoms(SpreadReader &in)
{
  ReadingAtoms t;
  auto &[null, m_in, P, s, c, T, phi, closed, keep_map, folds, short_chords, Fi, Fo, Fn, st,
         groups, gV, PhiV, FPhiV, iso, chain_pts, vband_pts, chain_g, hulls, isV, isV_rec,
         phiD, wA, C, F_C, F_Cmax, hi, lo, runs, record_c, record] = t;
  null = in.Get<bool>(), m_in = in.Get<std::size_t>();
  P = in.Vector<double>(), s = in.Vector<double>(), c = in.Vector<double>();
  T = in.Get<double>();
  phi = in.Vector<double>(), closed = in.Get<bool>();
  const bool kept = in.Get<std::uint8_t>() != 0;
  auto map = in.Vector<std::size_t>();
  keep_map = kept ? std::optional(std::move(map)) : std::nullopt;
  folds = in.Vector<double>(), short_chords = in.Get<std::size_t>();
  Fi = in.Vector<double>(), Fo = in.Vector<double>(), Fn = in.Vector<double>();
  st = in.Vector<double>();
  groups = GetEach<VertexGroup>(in, GetVertexGroup);
  gV = in.Vector<double>(), PhiV = in.Vector<double>(), FPhiV = in.Vector<double>();
  iso = GetEach<VertexGroup>(in, GetVertexGroup);
  chain_pts = in.Vector<double>(), vband_pts = in.Vector<double>();
  chain_g = GetEach<SharpGroup>(in, GetSharpGroup);
  hulls = in.Vector<std::array<double, 2>>();
  isV = in.Vector<std::uint8_t>(), isV_rec = in.Vector<std::uint8_t>();
  phiD = in.Vector<double>(), wA = in.Vector<double>();
  C = in.Vector<double>(), F_C = in.Vector<double>(), F_Cmax = in.Get<double>();
  hi = in.Vector<std::uint8_t>(), lo = in.Vector<std::uint8_t>();
  runs = GetEach<ConcRun>(in, GetConcRun);
  record_c = GetChordRecord(in), record = GetChordRecord(in);
  return t;
}

void Put(SpreadWriter &w, const SubCluster &s)
{
  const auto &[a, b, kind, theta, L, mix, cen, cmax, jnear, mnear, n_hull, F_theta, F_mix,
               F_cmax, F_L] = s;
  w.Put(a), w.Put(b), w.Put(kind), w.Put(theta), w.Put(L), w.Put(mix), w.Put(cen);
  w.Put(cmax), w.Put(jnear), w.Put(mnear), w.Put(n_hull);
  PutOptional(w, F_theta), PutOptional(w, F_mix), w.Put(F_cmax), PutOptional(w, F_L);
}

SubCluster GetSubCluster(SpreadReader &in)
{
  SubCluster s;
  auto &[a, b, kind, theta, L, mix, cen, cmax, jnear, mnear, n_hull, F_theta, F_mix, F_cmax,
         F_L] = s;
  a = in.Get<double>(), b = in.Get<double>(), kind = in.Get<char>();
  theta = in.Get<double>(), L = in.Get<double>(), mix = in.Get<double>();
  cen = in.Get<double>(), cmax = in.Get<double>();
  jnear = in.Get<bool>(), mnear = in.Get<bool>(), n_hull = in.Get<int>();
  F_theta = GetOptional<double>(in), F_mix = GetOptional<double>(in);
  F_cmax = in.Get<double>(), F_L = GetOptional<double>(in);
  return s;
}

void Put(SpreadWriter &w, const Member &m)
{
  const auto &[a, b, open_end, cls, why, subs, ts, tt, kap, dev, tail, b_dev, b_dev_type,
               theta, L, ctx, n_merged, mnear, near, ring] = m;
  w.Put(a), w.Put(b), w.Put(open_end), w.Put(cls), w.PutBytes(why);
  PutEach(w, subs, [](SpreadWriter &to, const SubCluster &s) { Put(to, s); });
  w.PutVector(ts), w.PutVector(tt), w.PutVector(kap), w.Put(dev), w.Put(tail);
  w.Put(b_dev), w.Put(b_dev_type), w.Put(theta), w.Put(L);
  PutOptional(w, ctx), w.Put(n_merged), w.Put(mnear);
  PutEach(w, near, [](SpreadWriter &to, const std::string &s) { to.PutBytes(s); });
  w.Put(ring);
}

Member GetMember(SpreadReader &in)
{
  Member m;
  auto &[a, b, open_end, cls, why, subs, ts, tt, kap, dev, tail, b_dev, b_dev_type, theta,
         L, ctx, n_merged, mnear, near, ring] = m;
  a = in.Get<double>(), b = in.Get<double>(), open_end = in.Get<bool>();
  cls = in.Get<MemberClass>(), why = std::string(in.Bytes());
  subs = GetEach<SubCluster>(in, GetSubCluster);
  ts = in.Vector<double>(), tt = in.Vector<double>(), kap = in.Vector<double>();
  dev = in.Get<double>(), tail = in.Get<TailCode>(), b_dev = in.Get<double>();
  b_dev_type = in.Get<std::array<double, 3>>();
  theta = in.Get<double>(), L = in.Get<double>();
  ctx = GetOptional<double>(in), n_merged = in.Get<int>(), mnear = in.Get<bool>();
  near = GetEach<std::string>(in,
                              [](SpreadReader &from) { return std::string(from.Bytes()); });
  ring = in.Get<bool>();
  return m;
}

void Put(SpreadWriter &w, const SectionPart &p)
{
  const auto &[lo, hi, ys, weights] = p;
  w.Put(lo), w.Put(hi), w.PutVector(ys), w.PutVector(weights);
}

SectionPart GetSectionPart(SpreadReader &in)
{
  SectionPart p;
  auto &[lo, hi, ys, weights] = p;
  lo = in.Get<double>(), hi = in.Get<double>();
  ys = in.Vector<double>(), weights = in.Vector<double>();
  return p;
}

void Put(SpreadWriter &w, const SectionDensityReading &k)
{
  const auto &[periodic, periodic_a, parts, own_total, fallback] = k;
  w.Put(periodic), w.PutVector(periodic_a);
  PutEach(w, parts, [](SpreadWriter &to, const SectionPart &p) { Put(to, p); });
  w.Put(own_total), w.Put(fallback);
}

SectionDensityReading GetSectionDensityReading(SpreadReader &in)
{
  SectionDensityReading k;
  auto &[periodic, periodic_a, parts, own_total, fallback] = k;
  periodic = in.Get<bool>(), periodic_a = in.Vector<double>();
  parts = GetEach<SectionPart>(in, GetSectionPart);
  own_total = in.Get<double>(), fallback = in.Get<int>();
  return k;
}

// The statement's texts are views of its own constants: each goes as its text and is read
// back as this process's view of the constant of that text, so that no pointer is sent.
std::string_view ConstantText(SpreadReader &in, std::span<const std::string_view> constants)
{
  const std::string_view text = in.Bytes();
  for (const std::string_view c : constants)
  {
    if (c == text)
    {
      return c;
    }
  }
  throw std::runtime_error(
      "identification v2 spread: a statement text not of its constants");
}

void Put(SpreadWriter &w, const TailRow &row)
{
  const auto &[name, length, angle, convex] = row;
  w.PutBytes(name), w.Put(length), w.Put(angle), w.Put(convex);
}

TailRow GetTailRow(SpreadReader &in)
{
  const auto &rows = kStatementDefaults.tail;
  std::array<std::string_view, kStatementDefaults.tail.size()> names;
  for (std::size_t i = 0; i < rows.size(); i++)
  {
    names[i] = rows[i].name;
  }
  TailRow row;
  auto &[name, length, angle, convex] = row;
  name = ConstantText(in, names);
  length = in.Get<double>(), angle = in.Get<double>(), convex = in.Get<int>();
  return row;
}

// The statement's parameters member by member (no padding byte goes out).
void Put(SpreadWriter &w, const StatementDefaults &p)
{
  const auto &[ell, ell_S, ell_L, c_hi, c_lo, band, g_merge, L_max, Theta_max, mix_max, P_c,
               D, rec_cap, S_chord, tau_id, g_join, n_sub_max, L_cap, Theta_merge,
               phi_corner, ell_V, dev_max, sigma_stable, rec_lo, coarse_reach, s_dev,
               g_strong, vtx_reach, joint_on_arc, phi_vertex, d_chain, node_max, s_dev_type,
               closing, sec_density, cell, st_uniform, tail] = p;
  for (const double v : {ell, ell_S, ell_L, c_hi, c_lo, band, g_merge, L_max, Theta_max,
                         mix_max, P_c, D, rec_cap, S_chord, tau_id, g_join})
  {
    w.Put(v);
  }
  w.Put(n_sub_max);
  for (const double v : {L_cap, Theta_merge, phi_corner, ell_V, dev_max, sigma_stable,
                         rec_lo, coarse_reach, s_dev, g_strong, vtx_reach})
  {
    w.Put(v);
  }
  w.Put(joint_on_arc), w.Put(phi_vertex), w.Put(d_chain), w.Put(node_max);
  w.Put(s_dev_type), w.Put(closing), w.PutBytes(sec_density), w.Put(cell),
      w.Put(st_uniform);
  for (const TailRow &row : tail)
  {
    Put(w, row);
  }
}

StatementDefaults GetStatementDefaults(SpreadReader &in)
{
  StatementDefaults p;
  auto &[ell, ell_S, ell_L, c_hi, c_lo, band, g_merge, L_max, Theta_max, mix_max, P_c, D,
         rec_cap, S_chord, tau_id, g_join, n_sub_max, L_cap, Theta_merge, phi_corner, ell_V,
         dev_max, sigma_stable, rec_lo, coarse_reach, s_dev, g_strong, vtx_reach,
         joint_on_arc, phi_vertex, d_chain, node_max, s_dev_type, closing, sec_density,
         cell, st_uniform, tail] = p;
  for (double *v : {&ell, &ell_S, &ell_L, &c_hi, &c_lo, &band, &g_merge, &L_max, &Theta_max,
                    &mix_max, &P_c, &D, &rec_cap, &S_chord, &tau_id, &g_join})
  {
    *v = in.Get<double>();
  }
  n_sub_max = in.Get<int>();
  for (double *v : {&L_cap, &Theta_merge, &phi_corner, &ell_V, &dev_max, &sigma_stable,
                    &rec_lo, &coarse_reach, &s_dev, &g_strong, &vtx_reach})
  {
    *v = in.Get<double>();
  }
  joint_on_arc = in.Get<bool>(), phi_vertex = in.Get<double>();
  d_chain = in.Get<double>(), node_max = in.Get<double>();
  s_dev_type = in.Get<std::array<double, 3>>(), closing = in.Get<bool>();
  sec_density = ConstantText(in, std::array{kStatementDefaults.sec_density});
  cell = in.Get<bool>(), st_uniform = in.Get<bool>();
  for (TailRow &row : tail)
  {
    row = GetTailRow(in);
  }
  return p;
}

}  // namespace

void PackChainReading(SpreadWriter &w, const ChainReading &reading)
{
  const auto &[atoms, clusters, ks, cells, n_closing, loop_window, loop_band, cons, p,
               metal_left, guard_X] = reading;
  Put(w, atoms);
  PutEach(w, clusters, [](SpreadWriter &to, const Member &m) { Put(to, m); });
  Put(w, ks);
  w.PutVector(cells[0]), w.PutVector(cells[1]);
  w.Put(n_closing), w.PutBytes(loop_window), w.Put(loop_band), w.Put(cons);
  Put(w, p), w.Put(metal_left), w.Put(guard_X);
}

ChainReading UnpackChainReading(SpreadReader &in)
{
  ChainReading reading;
  auto &[atoms, clusters, ks, cells, n_closing, loop_window, loop_band, cons, p, metal_left,
         guard_X] = reading;
  atoms = GetReadingAtoms(in);
  clusters = GetEach<Member>(in, GetMember);
  ks = GetSectionDensityReading(in);
  cells[0] = in.Vector<double>(), cells[1] = in.Vector<double>();
  n_closing = in.Get<int>(), loop_window = std::string(in.Bytes());
  loop_band = in.Get<bool>(), cons = in.Get<double>();
  p = GetStatementDefaults(in);
  metal_left = in.Get<bool>(), guard_X = in.Get<double>();
  return reading;
}

std::string PackChainReadingItem(double X, const StatementChain &chain,
                                 std::span<const double> others)
{
  SpreadWriter w;
  const auto &[P, closed, metal_left] = chain;
  w.Put(X), w.PutVector(P), w.Put(closed), w.Put(metal_left);
  w.PutRange(others.data(), others.size());
  return std::move(w.out);
}

// X is Classify's own (the input's, or the largest |coordinate| of all its chains: made
// by the root): the Guard of every chain is the one of the whole classification.
std::string ChainReadingKernel(std::string_view item)
{
  SpreadReader in{item};
  const double X = in.Get<double>();
  StatementChain chain;
  auto &[P, closed, metal_left] = chain;
  P = in.Vector<double>();
  closed = in.Get<bool>(), metal_left = in.Get<bool>();
  const std::vector<double> others = in.Vector<double>();
  const Guard guard(X, nullptr);
  SpreadWriter w;
  PackChainReading(w, StageB(guard, StageA(guard, chain), others, metal_left));
  return std::move(w.out);
}

std::string PackStationCurvatureItem(double X, const ChainReading &reading,
                                     std::span<const double> q)
{
  SpreadWriter w;
  w.Put(X);
  PackChainReading(w, reading);
  w.PutRange(q.data(), q.size());
  return std::move(w.out);
}

std::string StationCurvatureKernel(std::string_view item)
{
  SpreadReader in{item};
  const double X = in.Get<double>();
  const ChainReading reading = UnpackChainReading(in);
  const std::vector<double> q = in.Vector<double>();
  const Guard guard(X);
  const PointReading r = Read(guard, reading, q);
  SpreadWriter w;
  w.PutVector(r.code), w.PutVector(r.kR);
  return std::move(w.out);
}

std::size_t StationCurvaturePieces(const ChainReading &reading, std::size_t stations,
                                   std::size_t share)
{
  const auto below = [](const std::vector<double> &w)
  {
    return std::all_of(w.begin(), w.end(), [](double a) { return std::abs(a) < 0x1p960; });
  };
  bool weights = below(reading.ks.periodic_a);
  for (const SectionPart &part : reading.ks.parts)
  {
    weights = weights && below(part.w);
  }
  if (share == 0 || stations <= share || !weights)
  {
    return 1;
  }
  return (stations - 1) / share + 1;
}

std::size_t StationPieceStart(std::size_t j, std::size_t n, std::size_t k)
{
  return (k == 0) ? 0 : j * n / k;
}

std::vector<PointReading>
UnpackStationCurvatureReplies(std::span<const std::string> replies,
                              std::span<const std::size_t> counts)
{
  if (replies.size() != counts.size())
  {
    throw std::runtime_error(
        "identification v2 device stage: a call's station readings are "
        "not one a piece");
  }
  std::vector<PointReading> out(replies.size());
  for (std::size_t j = 0; j < replies.size(); j++)
  {
    SpreadReader from{replies[j]};
    out[j].code = from.Vector<std::int8_t>();
    out[j].kR = from.Vector<double>();
    if (out[j].code.size() != counts[j] || out[j].kR.size() != counts[j] ||
        from.at != replies[j].size())
    {
      throw std::runtime_error("identification v2 device stage: a piece's station readings "
                               "came back short or long");
    }
  }
  return out;
}

StationCurvatureSpread SpreadStationCurvatures(
    const RootSpread &spread, double X, std::span<const ChainReading *const> readings,
    std::span<const std::size_t> stations,
    const std::function<std::vector<double>(std::size_t)> &coordinates,
    const std::function<void(std::size_t, std::size_t, const PointReading &)> &place)
{
  if (stations.size() != readings.size())
  {
    throw std::logic_error("identification v2 device stage: the station counts are not "
                           "one a chain");
  }
  std::size_t all = 0;
  for (const std::size_t n : stations)
  {
    all += n;
  }
  const auto ranks = static_cast<std::size_t>(std::max(1, spread.Size()));
  const std::size_t share = (all + ranks - 1) / ranks;  // a fair share of the stations
  struct Piece
  {
    std::size_t chain, first, count;
  };
  std::vector<Piece> pieces;  // the pieces of `items`
  std::vector<std::string> items;
  std::size_t bytes = 0;
  StationCurvatureSpread told;
  const auto run = [&]()
  {
    const std::vector<std::string> read = spread.Run(SpreadKind::kStationCurvature, items);
    std::vector<std::size_t> counts;
    for (const Piece &piece : pieces)
    {
      counts.push_back(piece.count);
    }
    const std::vector<PointReading> got = UnpackStationCurvatureReplies(read, counts);
    for (std::size_t j = 0; j < pieces.size(); j++)
    {
      place(pieces[j].chain, pieces[j].first, got[j]);
    }
    pieces.clear(), items.clear(), bytes = 0, told.calls++;
  };
  for (std::size_t c = 0; c < readings.size(); c++)
  {
    if (stations[c] == 0)
    {
      continue;
    }
    const std::vector<double> q = coordinates(c);
    if (q.size() != stations[c])
    {
      throw std::logic_error(
          "identification v2 device stage: a chain's reading coordinates "
          "are not one a station");
    }
    const std::size_t n = q.size();
    const std::size_t k = StationCurvaturePieces(*readings[c], n, share);
    told.cut += (k > 1), told.pieces += k;
    for (std::size_t j = 0; j < k; j++)
    {
      const std::size_t lo = StationPieceStart(j, n, k),
                        hi = StationPieceStart(j + 1, n, k);
      pieces.push_back({c, lo, hi - lo});
      items.push_back(
          PackStationCurvatureItem(X, *readings[c], std::span(q).subspan(lo, hi - lo)));
      bytes += items.back().size();
      if (bytes >= kSpreadCallBytes)
      {
        run();
      }
    }
  }
  if (!items.empty())
  {
    run();
  }
  return told;
}

}  // namespace palace::identv2
