// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2statementio.hpp"

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iterator>
#include <stdexcept>
#include <type_traits>
#include <variant>
#include "models/identificationv2geometry.hpp"

namespace palace::identv2::io
{

namespace
{

template <class T>
constexpr const char *Descr()
{
  if constexpr (std::is_same_v<T, double>)
    return "<f8";
  else if constexpr (std::is_same_v<T, std::int64_t>)
    return "<i8";
  else if constexpr (std::is_same_v<T, std::uint8_t>)
    return "|u1";
  else
    return "|i1";
}

// The columns of a set, built chain by chain: Scalar one element, Vector values and their
// '.off', Count a list's '.off' (records then add their own fields).
class Writer
{
public:
  template <class T>
  void Scalar(const std::string &name, T v)
  {
    Col<T>(name).push_back(v);
  }
  template <class T>
  void Vector(const std::string &name, std::span<const T> v)
  {
    auto &c = Col<T>(name);
    c.insert(c.end(), v.begin(), v.end());
    Off(name).push_back(std::int64_t(c.size()));
  }
  void Indices(const std::string &name, std::span<const std::size_t> v)
  {
    std::vector<std::int64_t> w(v.begin(), v.end());
    Vector<std::int64_t>(name, w);
  }
  void Optional(const std::string &name, const std::optional<double> &v)
  {
    Scalar<double>(name, v.value_or(0.0));
    Scalar<std::uint8_t>(name + ".none", !v.has_value());
  }
  void Count(const std::string &list, std::size_t n)
  {
    auto &o = Off(list);
    o.push_back(o.back() + std::int64_t(n));
  }
  Columns Done() const
  {
    Columns out;
    for (const auto &[name, column] : cols_)
    {
      std::visit([&](const auto &c) { out[name] = Array(c); }, column);
    }
    return out;
  }

private:
  using Column = std::variant<std::vector<double>, std::vector<std::int64_t>,
                              std::vector<std::uint8_t>, std::vector<std::int8_t>>;
  std::map<std::string, Column> cols_;
  template <class T>
  std::vector<T> &Col(const std::string &name)
  {
    auto it = cols_.try_emplace(name, std::vector<T>{}).first;
    return std::get<std::vector<T>>(it->second);
  }
  std::vector<std::int64_t> &Off(const std::string &name)
  {
    auto it = cols_.try_emplace(name + ".off", std::vector<std::int64_t>{0}).first;
    return std::get<std::vector<std::int64_t>>(it->second);
  }
  template <class T>
  static npy::NpyArray Array(const std::vector<T> &c)
  {
    npy::NpyArray a;
    a.descr = Descr<T>();
    a.shape = {c.size()};
    a.data.assign(reinterpret_cast<const char *>(c.data()), c.size() * sizeof(T));
    return a;
  }
};

// The columns of a set, read chain by chain (or record by record): a column absent from the
// set reads empty (a per-chain asset of the suite holds res's atoms only).
class Reader
{
public:
  explicit Reader(const Columns &in) : in_(in) {}
  bool Has(const std::string &name) const { return in_.count(name) > 0; }
  template <class T>
  T Scalar(const std::string &name, std::size_t k) const
  {
    return Has(name) ? Values<T>(name).at(k) : T{};
  }
  template <class T>
  std::vector<T> Vector(const std::string &name, std::size_t k) const
  {
    if (!Has(name))
    {
      return {};
    }
    const auto [i0, i1] = Range(name, k);
    const auto &v = Values<T>(name);
    return std::vector<T>(v.begin() + i0, v.begin() + i1);
  }
  std::vector<std::size_t> Indices(const std::string &name, std::size_t k) const
  {
    const auto v = Vector<std::int64_t>(name, k);
    return std::vector<std::size_t>(v.begin(), v.end());
  }
  std::optional<double> Optional(const std::string &name, std::size_t k) const
  {
    return Scalar<std::uint8_t>(name + ".none", k) ? std::nullopt
                                                   : std::optional(Scalar<double>(name, k));
  }
  // A list's records of chain (or record) k: [i0, i1).
  std::pair<std::size_t, std::size_t> Range(const std::string &list, std::size_t k) const
  {
    if (!Has(list + ".off"))
    {
      return {0, 0};
    }
    const auto &o = Values<std::int64_t>(list + ".off");
    return {std::size_t(o.at(k)), std::size_t(o.at(k + 1))};
  }
  std::size_t Chains() const { return Values<std::int64_t>("P.off").size() - 1; }

private:
  const Columns &in_;
  mutable std::map<std::string,
                   std::variant<std::vector<double>, std::vector<std::int64_t>,
                                std::vector<std::uint8_t>, std::vector<std::int8_t>>>
      cache_;
  template <class T>
  const std::vector<T> &Values(const std::string &name) const
  {
    if (auto it = cache_.find(name); it != cache_.end())
    {
      return std::get<std::vector<T>>(it->second);
    }
    const auto &a = in_.at(name);
    if (a.descr != Descr<T>() || a.shape.size() != 1 || a.fortran_order ||
        a.data.size() != a.shape[0] * sizeof(T))
    {
      throw std::runtime_error("statement io: column " + name + " is " + a.descr +
                               ", expected " + Descr<T>() + " of one dimension");
    }
    std::vector<T> v(a.shape[0]);
    std::memcpy(v.data(), a.data.data(), v.size() * sizeof(T));
    return std::get<std::vector<T>>(cache_.emplace(name, std::move(v)).first->second);
  }
};

void PutGroups(Writer &w, const std::string &list, std::span<const VertexGroup> groups)
{
  w.Count(list, groups.size());
  for (const auto &g : groups)
  {
    w.Indices(list + ".idx", g.idx);
    w.Scalar(list + ".a", g.a);
    w.Scalar(list + ".b", g.b);
    w.Scalar(list + ".sign", g.sign);
    w.Scalar<std::uint8_t>(list + ".soft", g.soft);
  }
}

std::vector<VertexGroup> GetGroups(const Reader &r, const std::string &list, std::size_t k)
{
  std::vector<VertexGroup> groups;
  for (auto [j, j1] = r.Range(list, k); j < j1; j++)
  {
    groups.push_back({r.Indices(list + ".idx", j), r.Scalar<double>(list + ".a", j),
                      r.Scalar<double>(list + ".b", j), r.Scalar<double>(list + ".sign", j),
                      r.Scalar<std::uint8_t>(list + ".soft", j) != 0});
  }
  return groups;
}

void PutSharp(Writer &w, std::span<const SharpGroup> groups)
{
  w.Count("chain_g", groups.size());
  for (const auto &g : groups)
  {
    w.Scalar("chain_g.lo", g.lo);
    w.Scalar("chain_g.hi", g.hi);
    w.Indices("chain_g.idx", g.idx);
    w.Scalar("chain_g.sign", g.sign);
    w.Scalar("chain_g.peak", g.peak);
    w.Scalar("chain_g.tot", g.tot);
    w.Optional("chain_g.F_pk", g.F_pk);
    w.Optional("chain_g.F_tot", g.F_tot);
  }
}

std::vector<SharpGroup> GetSharp(const Reader &r, std::size_t k)
{
  std::vector<SharpGroup> groups;
  for (auto [j, j1] = r.Range("chain_g", k); j < j1; j++)
  {
    groups.push_back({r.Scalar<double>("chain_g.lo", j), r.Scalar<double>("chain_g.hi", j),
                      r.Indices("chain_g.idx", j), r.Scalar<double>("chain_g.sign", j),
                      r.Scalar<double>("chain_g.peak", j),
                      r.Scalar<double>("chain_g.tot", j), r.Optional("chain_g.F_pk", j),
                      r.Optional("chain_g.F_tot", j)});
  }
  return groups;
}

void PutRuns(Writer &w, std::span<const ConcRun> runs)
{
  w.Count("runs", runs.size());
  for (const auto &run : runs)
  {
    w.Count("runs.cores", run.cores.size());
    for (const auto &core : run.cores)
    {
      w.Scalar("runs.cores.a", core.a);
      w.Scalar("runs.cores.b", core.b);
      w.Scalar("runs.cores.cmax", core.cmax);
    }
    w.Scalar<std::uint8_t>("runs.full", run.full);
    w.Scalar<std::int64_t>("runs.i0", run.i0);
    w.Scalar<std::int64_t>("runs.i1", run.i1);
    w.Vector<double>("runs.gaps_c", run.gaps_c);
    w.Vector<double>("runs.F_cores", run.F_cores);
    w.Vector<double>("runs.F_gaps", run.F_gaps);
    w.Scalar<std::uint8_t>("runs.jn_in", run.jn_in);
    w.Scalar<std::uint8_t>("runs.jn_out", run.jn_out);
  }
}

std::vector<ConcRun> GetRuns(const Reader &r, std::size_t k)
{
  std::vector<ConcRun> runs;
  for (auto [j, j1] = r.Range("runs", k); j < j1; j++)
  {
    ConcRun run;
    for (auto [q, q1] = r.Range("runs.cores", j); q < q1; q++)
    {
      run.cores.push_back({r.Scalar<double>("runs.cores.a", q),
                           r.Scalar<double>("runs.cores.b", q),
                           r.Scalar<double>("runs.cores.cmax", q)});
    }
    run.full = r.Scalar<std::uint8_t>("runs.full", j) != 0;
    run.i0 = std::size_t(r.Scalar<std::int64_t>("runs.i0", j));
    run.i1 = std::size_t(r.Scalar<std::int64_t>("runs.i1", j));
    run.gaps_c = r.Vector<double>("runs.gaps_c", j);
    run.F_cores = r.Vector<double>("runs.F_cores", j);
    run.F_gaps = r.Vector<double>("runs.F_gaps", j);
    run.jn_in = r.Scalar<std::uint8_t>("runs.jn_in", j) != 0;
    run.jn_out = r.Scalar<std::uint8_t>("runs.jn_out", j) != 0;
    runs.push_back(std::move(run));
  }
  return runs;
}

void PutRecord(Writer &w, const std::string &name, const ChordRecord &record)
{
  w.Vector<double>(name + ".sag", record.sag);
  w.Vector<double>(name + ".b", record.b);
  w.Vector<double>(name + ".joint", record.joint);
}

ChordRecord GetRecord(const Reader &r, const std::string &name, std::size_t k)
{
  return {r.Vector<double>(name + ".sag", k), r.Vector<double>(name + ".b", k),
          r.Vector<double>(name + ".joint", k)};
}

std::vector<double> Flat(std::span<const std::array<double, 2>> pairs)
{
  std::vector<double> v;
  for (const auto &p : pairs)
  {
    v.insert(v.end(), p.begin(), p.end());
  }
  return v;
}

void PutAtoms(Writer &w, const ReadingAtoms &a)
{
  w.Scalar<std::uint8_t>("null", a.null);
  w.Scalar<std::int64_t>("m_in", a.m_in);
  w.Vector<double>("P", a.P);
  w.Vector<double>("s", a.s);
  w.Vector<double>("c", a.c);
  w.Scalar("T", a.T);
  w.Vector<double>("phi", a.phi);
  w.Scalar<std::uint8_t>("closed", a.closed);
  w.Scalar<std::uint8_t>("keep_map.none", !a.keep_map.has_value());
  w.Indices("keep_map", a.keep_map.value_or(std::vector<std::size_t>{}));
  for (const auto &[name, v] : {std::pair{"folds", &a.folds},
                                {"Fi", &a.Fi},
                                {"Fo", &a.Fo},
                                {"Fn", &a.Fn},
                                {"st", &a.st},
                                {"gV", &a.gV},
                                {"PhiV", &a.PhiV},
                                {"FPhiV", &a.FPhiV},
                                {"chain_pts", &a.chain_pts},
                                {"vband_pts", &a.vband_pts},
                                {"phiD", &a.phiD},
                                {"wA", &a.wA},
                                {"C", &a.C},
                                {"F_C", &a.F_C}})
  {
    w.Vector<double>(name, *v);
  }
  PutGroups(w, "groups", a.groups);
  PutGroups(w, "iso", a.iso);
  PutSharp(w, a.chain_g);
  w.Vector<double>("hulls", Flat(a.hulls));
  w.Vector<std::uint8_t>("isV", a.isV);
  w.Vector<std::uint8_t>("isV_rec", a.isV_rec);
  w.Scalar("F_Cmax", a.F_Cmax);
  w.Vector<std::uint8_t>("hi", a.hi);
  w.Vector<std::uint8_t>("lo", a.lo);
  PutRuns(w, a.runs);
  PutRecord(w, "record_c", a.record_c);
  PutRecord(w, "record", a.record);
}

ReadingAtoms GetAtoms(const Reader &r, std::size_t k)
{
  ReadingAtoms a;
  a.null = r.Scalar<std::uint8_t>("null", k) != 0;
  a.m_in = std::size_t(r.Scalar<std::int64_t>("m_in", k));
  a.P = r.Vector<double>("P", k);
  a.s = r.Vector<double>("s", k);
  a.c = r.Vector<double>("c", k);
  a.T = r.Scalar<double>("T", k);
  a.phi = r.Vector<double>("phi", k);
  a.closed = r.Scalar<std::uint8_t>("closed", k) != 0;
  if (r.Has("keep_map.none") && !r.Scalar<std::uint8_t>("keep_map.none", k))
  {
    a.keep_map = r.Indices("keep_map", k);
  }
  for (const auto &[name, v] : {std::pair{"folds", &a.folds},
                                {"Fi", &a.Fi},
                                {"Fo", &a.Fo},
                                {"Fn", &a.Fn},
                                {"st", &a.st},
                                {"gV", &a.gV},
                                {"PhiV", &a.PhiV},
                                {"FPhiV", &a.FPhiV},
                                {"chain_pts", &a.chain_pts},
                                {"vband_pts", &a.vband_pts},
                                {"phiD", &a.phiD},
                                {"wA", &a.wA},
                                {"C", &a.C},
                                {"F_C", &a.F_C}})
  {
    *v = r.Vector<double>(name, k);
  }
  a.groups = GetGroups(r, "groups", k);
  a.iso = GetGroups(r, "iso", k);
  a.chain_g = GetSharp(r, k);
  const auto hulls = r.Vector<double>("hulls", k);
  for (std::size_t j = 0; j + 1 < hulls.size(); j += 2)
  {
    a.hulls.push_back({hulls[j], hulls[j + 1]});
  }
  a.isV = r.Vector<std::uint8_t>("isV", k);
  a.isV_rec = r.Vector<std::uint8_t>("isV_rec", k);
  a.F_Cmax = r.Scalar<double>("F_Cmax", k);
  a.hi = r.Vector<std::uint8_t>("hi", k);
  a.lo = r.Vector<std::uint8_t>("lo", k);
  a.runs = GetRuns(r, k);
  a.record_c = GetRecord(r, "record_c", k);
  a.record = GetRecord(r, "record", k);
  return a;
}

// A seam name as its code: its index in kSeamBits + 1, 0 = '' (the file's None too).
std::int8_t SeamCode(const std::string &name)
{
  if (name.empty())
  {
    return 0;
  }
  for (std::size_t j = 0; j < kSeamBits.size(); j++)
  {
    if (name == kSeamBits[j].name)
    {
      return std::int8_t(j + 1);
    }
  }
  throw std::runtime_error("statement io: no seam named '" + name + "'");
}

std::string SeamName(std::int8_t code)
{
  return code == 0 ? std::string() : std::string(kSeamBits.at(std::size_t(code - 1)).name);
}

void PutSubs(Writer &w, std::span<const SubCluster> subs)
{
  const std::string L = "clusters.subs";
  w.Count(L, subs.size());
  for (const auto &k : subs)
  {
    for (const auto &[name, v] : {std::pair{".a", k.a},
                                  {".b", k.b},
                                  {".theta", k.theta},
                                  {".L", k.L},
                                  {".mix", k.mix},
                                  {".cen", k.cen},
                                  {".cmax", k.cmax},
                                  {".F_cmax", k.F_cmax}})
    {
      w.Scalar<double>(L + name, v);
    }
    w.Scalar<std::int8_t>(L + ".kind", std::int8_t(k.kind));
    w.Scalar<std::uint8_t>(L + ".jnear", k.jnear);
    w.Scalar<std::uint8_t>(L + ".mnear", k.mnear);
    w.Scalar<std::int64_t>(L + ".n_hull", k.n_hull);
    w.Optional(L + ".F_theta", k.F_theta);
    w.Optional(L + ".F_mix", k.F_mix);
    w.Optional(L + ".F_L", k.F_L);
  }
}

std::vector<SubCluster> GetSubs(const Reader &r, std::size_t m)
{
  const std::string L = "clusters.subs";
  std::vector<SubCluster> subs;
  for (auto [j, j1] = r.Range(L, m); j < j1; j++)
  {
    SubCluster k;
    for (const auto &[name, v] : {std::pair{".a", &k.a},
                                  {".b", &k.b},
                                  {".theta", &k.theta},
                                  {".L", &k.L},
                                  {".mix", &k.mix},
                                  {".cen", &k.cen},
                                  {".cmax", &k.cmax},
                                  {".F_cmax", &k.F_cmax}})
    {
      *v = r.Scalar<double>(L + name, j);
    }
    k.kind = char(r.Scalar<std::int8_t>(L + ".kind", j));
    k.jnear = r.Scalar<std::uint8_t>(L + ".jnear", j) != 0;
    k.mnear = r.Scalar<std::uint8_t>(L + ".mnear", j) != 0;
    k.n_hull = int(r.Scalar<std::int64_t>(L + ".n_hull", j));
    k.F_theta = r.Optional(L + ".F_theta", j);
    k.F_mix = r.Optional(L + ".F_mix", j);
    // round 19i's F_L (an asset written before it holds none)
    k.F_L = r.Has(L + ".F_L.none") ? r.Optional(L + ".F_L", j) : std::nullopt;
    subs.push_back(std::move(k));
  }
  return subs;
}

void PutMembers(Writer &w, std::span<const Member> members)
{
  const std::string L = "clusters";
  w.Count(L, members.size());
  for (const auto &m : members)
  {
    for (const auto &[name, v] : {std::pair{".a", m.a},
                                  {".b", m.b},
                                  {".dev", m.dev},
                                  {".b_dev", m.b_dev},
                                  {".theta", m.theta},
                                  {".L", m.L}})
    {
      w.Scalar<double>(L + name, v);
    }
    w.Scalar<std::uint8_t>(L + ".open_end", m.open_end);
    w.Scalar<std::uint8_t>(L + ".cls", std::uint8_t(m.cls));
    w.Scalar<std::int8_t>(L + ".why", SeamCode(m.why));
    PutSubs(w, m.subs);
    w.Vector<double>(L + ".ts", m.ts);
    w.Vector<double>(L + ".tt", m.tt);
    w.Vector<double>(L + ".kap", m.kap);
    w.Scalar<std::int8_t>(L + ".tail", std::int8_t(m.tail));
    w.Vector<double>(L + ".b_dev_type", m.b_dev_type);
    w.Optional(L + ".ctx", m.ctx);
    w.Scalar<std::int64_t>(L + ".n_merged", m.n_merged);
    w.Scalar<std::uint8_t>(L + ".mnear", m.mnear);
    std::vector<std::int8_t> near;
    for (const auto &name : m.near)
    {
      near.push_back(SeamCode(name));
    }
    w.Vector<std::int8_t>(L + ".near", near);
  }
}

std::vector<Member> GetMembers(const Reader &r, std::size_t k)
{
  const std::string L = "clusters";
  std::vector<Member> members;
  for (auto [j, j1] = r.Range(L, k); j < j1; j++)
  {
    Member m;
    for (const auto &[name, v] : {std::pair{".a", &m.a},
                                  {".b", &m.b},
                                  {".dev", &m.dev},
                                  {".b_dev", &m.b_dev},
                                  {".theta", &m.theta},
                                  {".L", &m.L}})
    {
      *v = r.Scalar<double>(L + name, j);
    }
    m.open_end = r.Scalar<std::uint8_t>(L + ".open_end", j) != 0;
    m.cls = MemberClass(r.Scalar<std::uint8_t>(L + ".cls", j));
    m.why = SeamName(r.Scalar<std::int8_t>(L + ".why", j));
    m.subs = GetSubs(r, j);
    m.ts = r.Vector<double>(L + ".ts", j);
    m.tt = r.Vector<double>(L + ".tt", j);
    m.kap = r.Vector<double>(L + ".kap", j);
    m.tail = TailCode(r.Scalar<std::int8_t>(L + ".tail", j));
    const auto bt = r.Vector<double>(L + ".b_dev_type", j);
    std::copy_n(bt.begin(), std::min(bt.size(), m.b_dev_type.size()), m.b_dev_type.begin());
    m.ctx = r.Optional(L + ".ctx", j);
    m.n_merged = int(r.Scalar<std::int64_t>(L + ".n_merged", j));
    m.mnear = r.Scalar<std::uint8_t>(L + ".mnear", j) != 0;
    for (auto code : r.Vector<std::int8_t>(L + ".near", j))
    {
      m.near.push_back(SeamName(code));
    }
    members.push_back(std::move(m));
  }
  return members;
}

void PutDensity(Writer &w, const SectionDensityReading &ks)
{
  w.Scalar<std::uint8_t>("ks.periodic", ks.periodic);
  w.Vector<double>("ks.periodic_a", ks.periodic_a);
  w.Count("ks.parts", ks.parts.size());
  for (const auto &part : ks.parts)
  {
    w.Scalar("ks.parts.lo", part.lo);
    w.Scalar("ks.parts.hi", part.hi);
    w.Vector<double>("ks.parts.ys", part.ys);
    w.Vector<double>("ks.parts.w", part.w);
  }
  w.Scalar("ks.own_total", ks.own_total);
  w.Scalar<std::int64_t>("ks.fallback", ks.fallback);
}

SectionDensityReading GetDensity(const Reader &r, std::size_t k)
{
  SectionDensityReading ks;
  ks.periodic = r.Scalar<std::uint8_t>("ks.periodic", k) != 0;
  ks.periodic_a = r.Vector<double>("ks.periodic_a", k);
  for (auto [j, j1] = r.Range("ks.parts", k); j < j1; j++)
  {
    ks.parts.push_back(
        {r.Scalar<double>("ks.parts.lo", j), r.Scalar<double>("ks.parts.hi", j),
         r.Vector<double>("ks.parts.ys", j), r.Vector<double>("ks.parts.w", j)});
  }
  ks.own_total = r.Scalar<double>("ks.own_total", k);
  ks.fallback = int(r.Scalar<std::int64_t>("ks.fallback", k));
  return ks;
}

// One chain of a bridge family through P1's exact filter into its case.
void AddFamilyChain(const Columns &family, const std::string &c, FamilyCase &fc)
{
  const auto &Parray = family.at(c + "__P");
  const auto values = npy::Float64Values(Parray);
  const auto meta = npy::Float64Values(family.at(c + "__meta"));
  if (Parray.shape.size() != 2 || (Parray.shape[1] != 2 && Parray.shape[1] != 3) ||
      meta.size() != 3 || (fc.R != 0.0 && meta[2] != fc.R))
  {
    throw std::runtime_error("statement io: chain " + c +
                             " is not (n, 2|3) with (closed, X, R)");
  }
  const std::size_t n = Parray.shape[0], d = Parray.shape[1];
  std::vector<double> P3(3 * n, 0.0), xy(2 * n);
  for (std::size_t i = 0; i < n; i++)
  {
    std::copy_n(&values[d * i], d, &P3[3 * i]);
    std::copy_n(&values[d * i], 2, &xy[2 * i]);
  }
  std::vector<std::uint8_t> fixed;
  if (auto it = family.find(c + "__fixed"); it != family.end())
  {
    fixed.assign(it->second.data.begin(), it->second.data.end());
  }
  const auto kept = KeptNodes(P3, meta[0] != 0.0, meta[1], meta[2], fixed);
  StatementChain chain;
  chain.closed = meta[0] != 0.0;
  for (auto i : kept)
  {
    chain.P.insert(chain.P.end(), {xy[2 * i], xy[2 * i + 1]});
  }
  if (auto it = family.find(c + "__metal_left"); it != family.end())
  {
    chain.metal_left = it->second.data.at(0) != 0;
  }
  fc.input.chains.push_back(std::move(chain));
  fc.input.others.emplace_back();
  fc.input.X = std::max(fc.input.X, meta[1]);
  fc.kept.push_back(kept);
  fc.R = meta[2];
}

}  // namespace

Columns AtomsColumns(std::span<const ReadingAtoms> atoms)
{
  Writer w;
  for (const auto &a : atoms)
  {
    PutAtoms(w, a);
  }
  return w.Done();
}

std::vector<ReadingAtoms> AtomsFromColumns(const Columns &columns)
{
  const Reader r(columns);
  std::vector<ReadingAtoms> atoms;
  for (std::size_t k = 0; k < r.Chains(); k++)
  {
    atoms.push_back(GetAtoms(r, k));
  }
  return atoms;
}

Columns StageAColumns(std::span<const StageAChain> chains)
{
  Writer w;
  for (const auto &c : chains)
  {
    PutAtoms(w, c.atoms);
    w.Vector<double>("others", c.others);
    w.Scalar<std::uint8_t>("metal_left", c.metal_left);
    w.Scalar("guard_X", c.X);
  }
  return w.Done();
}

std::vector<StageAChain> StageAFromColumns(const Columns &columns)
{
  const Reader r(columns);
  std::vector<StageAChain> chains;
  for (std::size_t k = 0; k < r.Chains(); k++)
  {
    chains.push_back({GetAtoms(r, k), r.Vector<double>("others", k),
                      !r.Has("metal_left") || r.Scalar<std::uint8_t>("metal_left", k) != 0,
                      r.Scalar<double>("guard_X", k)});
  }
  return chains;
}

Columns ReadingColumns(std::span<const ChainReading> readings)
{
  Writer w;
  for (const auto &x : readings)
  {
    PutAtoms(w, x.atoms);
    PutMembers(w, x.clusters);
    PutDensity(w, x.ks);
    w.Vector<double>("cells.wl", x.cells[0]);
    w.Vector<double>("cells.wr", x.cells[1]);
    w.Scalar<std::int64_t>("n_closing", x.n_closing);
    w.Scalar<std::int8_t>("loop_window", SeamCode(x.loop_window));
    w.Scalar<std::uint8_t>("loop_band", x.loop_band);
    w.Scalar("cons", x.cons);
    w.Scalar<std::uint8_t>("metal_left", x.metal_left);
    w.Scalar("guard_X", x.guard_X);
  }
  return w.Done();
}

std::vector<ChainReading> ReadingsFromColumns(const Columns &columns)
{
  const Reader r(columns);
  std::vector<ChainReading> readings;
  for (std::size_t k = 0; k < r.Chains(); k++)
  {
    ChainReading x;
    x.atoms = GetAtoms(r, k);
    x.clusters = GetMembers(r, k);
    x.ks = GetDensity(r, k);
    x.cells = {r.Vector<double>("cells.wl", k), r.Vector<double>("cells.wr", k)};
    x.n_closing = int(r.Scalar<std::int64_t>("n_closing", k));
    x.loop_window = SeamName(r.Scalar<std::int8_t>("loop_window", k));
    x.loop_band = r.Scalar<std::uint8_t>("loop_band", k) != 0;
    x.cons = r.Scalar<double>("cons", k);
    x.metal_left = !r.Has("metal_left") || r.Scalar<std::uint8_t>("metal_left", k) != 0;
    x.guard_X = r.Scalar<double>("guard_X", k);
    readings.push_back(std::move(x));
  }
  return readings;
}

Columns ReadColumns(const fs::path &path)
{
  if (!fs::is_directory(path))
  {
    return npy::ReadNpz(path);
  }
  Columns columns;
  for (const auto &entry : fs::directory_iterator(path))
  {
    if (entry.path().extension() == ".npy")
    {
      std::ifstream in(entry.path(), std::ios::binary);
      const std::string bytes((std::istreambuf_iterator<char>(in)),
                              std::istreambuf_iterator<char>());
      columns[entry.path().stem().string()] = npy::ParseNpy(bytes);
    }
  }
  return columns;
}

void WriteColumns(const fs::path &dir, const Columns &columns)
{
  fs::create_directories(dir);
  for (const auto &[name, array] : columns)
  {
    npy::WriteNpy(dir / (name + ".npy"), array);
  }
}

std::vector<FamilyCase> FamilyCases(const Columns &family)
{
  std::map<std::string, std::map<std::size_t, std::string>> cases;
  for (const auto &[name, array] : family)
  {
    if (name.ends_with("__P"))
    {
      const std::string c = name.substr(0, name.size() - 3);
      const auto hash = c.rfind('#');
      const std::size_t k =
          (hash == std::string::npos) ? 0 : std::stoul(c.substr(hash + 1));
      cases[c.substr(0, hash)][k] = c;
    }
  }
  std::vector<FamilyCase> out;
  for (const auto &[name, chains] : cases)
  {
    FamilyCase fc{name, {}, {}, 0.0};
    for (const auto &[k, c] : chains)
    {
      AddFamilyChain(family, c, fc);
    }
    out.push_back(std::move(fc));
  }
  return out;
}

}  // namespace palace::identv2::io
