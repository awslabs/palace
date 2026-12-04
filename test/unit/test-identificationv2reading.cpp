// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, STAGE A of the class statement
// (identificationv2reading.cpp with identificationv2polyline.cpp) against the pinned file's
// own arrays: the concentration sum (kernel-cases.json), the in-tree stage-A fixture, and
// THE STAGE-A GATE (design note 10.2 G13; brief 18 A1-A3) on the sets' assets with the
// stage-A guard records (G9).

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <random>
#include <set>
#include <span>
#include <sstream>
#include <string>
#include <vector>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "identificationv2statementio.hpp"
#include "models/identificationv2sites.hpp"
#include "models/identificationv2statement.hpp"

namespace palace::identv2
{

// The factor at an extremum of computed keys (gap G-U32, ruling P2-R14), defined in
// identificationv2reading.cpp (stage A's one place for that choice).
double FactorAtMaximum(const Guard &guard, GuardKind kind, std::span<const double> keys,
                       std::span<const double> F);
double FactorAtMinimum(const Guard &guard, GuardKind kind, std::span<const double> keys,
                       std::span<const double> F);
// groups = sort_by(10a:649:e, groups + iso, ...) and isV (round 19i's e), defined there.
void JoinGroups(const Guard &guard, ReadingAtoms &atoms);

}  // namespace palace::identv2

using namespace palace;

namespace
{

std::vector<double> Hexes(const nlohmann::json &j)
{
  std::vector<double> v;
  for (const auto &x : j)
  {
    v.push_back(std::strtod(x.at("hex").get<std::string>().c_str(), nullptr));
  }
  return v;
}

// A column's values (its bits, as NumPy stored them).
template <class T>
std::vector<T> Values(const identv2::io::Columns &cols, const std::string &name)
{
  const auto &a = cols.at(name);
  std::vector<T> v(a.data.size() / sizeof(T));
  std::memcpy(v.data(), a.data.data(), v.size() * sizeof(T));
  return v;
}

// THE STAGE-A INPUTS (<set>-in.npz, written by the lane tool stagea_inputs.py from the
// harness, in the assets' chain order): per chain the chain classify_chain read (P rows x,
// y after the harness's exact filter), closed, metal_left and the guard's X.
struct StageAInput
{
  identv2::StatementChain chain;
  double X;
};

std::vector<StageAInput> StageAInputs(const identv2::io::Columns &cols)
{
  const auto P = Values<double>(cols, "P"), X = Values<double>(cols, "guard_X");
  const auto off = Values<std::int64_t>(cols, "P.off");
  const auto closed = Values<std::uint8_t>(cols, "closed");
  const auto left = Values<std::uint8_t>(cols, "metal_left");
  std::vector<StageAInput> in;
  for (std::size_t k = 0; k + 1 < off.size(); k++)
  {
    in.push_back({{std::vector<double>(P.begin() + off[k], P.begin() + off[k + 1]),
                   closed[k] != 0, left[k] != 0},
                  X[k]});
  }
  return in;
}

// THE COMPARE of design note 10.2 G13 (compare_chain_reading.py's rule): discrete fields
// exact, first-order factors (a field named F...) within 1e-9 relative, every other float
// within tau absolute, NaN where NaN. Per field the chains that differ, and the first
// differences named.
class AtomsCompare
{
public:
  // discrete: the discrete fields only (a float field's size, not its values).
  explicit AtomsCompare(double tau, bool discrete = false) : tau_(tau), discrete_(discrete)
  {
  }
  bool Chain(const identv2::ReadingAtoms &got, const identv2::ReadingAtoms &want, bool full,
             std::size_t k);
  const std::map<std::string, long> &Fails() const { return fails_; }
  const std::vector<std::string> &First() const { return first_; }
  double MaxKey() const { return max_key_; }
  double MaxFactor() const { return max_factor_; }
  const std::vector<std::string> &Ties() const { return ties_; }

private:
  void Floats(const std::string &f, std::span<const double> a, std::span<const double> b);
  template <class T>
  void Exact(const std::string &f, const T &a, const T &b)
  {
    if (!(a == b))
    {
      Fail(f, "exact");
    }
  }
  void Fail(const std::string &f, const std::string &what);
  void Groups(const std::string &f, std::span<const identv2::VertexGroup> a,
              std::span<const identv2::VertexGroup> b);
  void Record(const std::string &f, const identv2::ChordRecord &a,
              const identv2::ChordRecord &b);
  void Full(const identv2::ReadingAtoms &got, const identv2::ReadingAtoms &want);
  void AtMax(const std::string &f, double got, double want, std::span<const double> keys,
             std::span<const double> F);
  void RunFactors(const identv2::ConcRun &a, const identv2::ConcRun &b,
                  const identv2::ReadingAtoms &want);
  double tau_, max_key_ = 0.0, max_factor_ = 0.0;
  bool discrete_;
  std::size_t chain_ = 0;
  std::set<std::string> failed_;
  std::map<std::string, long> fails_;
  std::vector<std::string> first_, ties_;
};

void AtomsCompare::Fail(const std::string &f, const std::string &what)
{
  if (failed_.insert(f).second)
  {
    fails_[f]++;
    if (first_.size() < 24)
    {
      first_.push_back("chain " + std::to_string(chain_) + " " + f + ": " + what);
    }
  }
}

void AtomsCompare::Floats(const std::string &f, std::span<const double> a,
                          std::span<const double> b)
{
  if (a.size() != b.size())
  {
    return Fail(f, "size " + std::to_string(a.size()) + " for " + std::to_string(b.size()));
  }
  if (discrete_)
  {
    return;
  }
  const std::string last =
      f.substr(f.rfind('.') == std::string::npos ? 0 : f.rfind('.') + 1);
  const bool factor = last.starts_with("F");
  for (std::size_t i = 0; i < a.size(); i++)
  {
    if (a[i] == b[i] || (std::isnan(a[i]) && std::isnan(b[i])))
    {
      continue;
    }
    const double d = std::abs(a[i] - b[i]);
    const double lim = factor ? 1e-9 * std::max(std::abs(a[i]), std::abs(b[i])) : tau_;
    (factor ? max_factor_ : max_key_) =
        std::max(factor ? max_factor_ : max_key_, factor ? d / std::abs(b[i]) : d);
    if (!(d <= lim))
    {
      std::ostringstream o;
      o.precision(17);
      o << "[" << i << "] " << a[i] << " for " << b[i];
      return Fail(f, o.str());
    }
  }
}

// RULING P2-R12 (the one place of the rule): a factor the pinned file forms as the F at the
// maximum of computed keys (_f_at_max [10ah:181-184]: F_Cmax at C's minimum [10ah:678], a
// node group's peak F_pk [:368], a core's F_cores [:693], a gap's F_gaps [:700-701]) is
// equal when it is, within 1e-9 relative, the pinned F of ANY candidate whose key (the
// pinned file's) is within tau of their maximum: an argmax of keys equal within the
// arithmetic bound is not pinned (gap G-U32). Every such tie is counted and listed; any
// other difference fails.
void AtomsCompare::AtMax(const std::string &f, double got, double want,
                         std::span<const double> keys, std::span<const double> F)
{
  auto near = [](double x, double y)
  { return x == y || std::abs(x - y) <= 1e-9 * std::max(std::abs(x), std::abs(y)); };
  if (discrete_ || near(got, want) || keys.empty())
  {
    return Floats(f, {&got, 1}, {&want, 1});
  }
  double kmax = keys[0];
  std::size_t imax = 0;
  for (std::size_t i = 0; i < keys.size(); i++)
  {
    imax = (keys[i] > kmax) ? i : imax;
    kmax = std::max(kmax, keys[i]);
  }
  for (std::size_t i = 0; i < keys.size(); i++)
  {
    if (std::abs(keys[i] - kmax) <= tau_ && near(got, F[i]))
    {
      std::ostringstream o;
      o.precision(17);
      o << "chain " << chain_ << " " << f << ": stations +" << imax << " / +" << i
        << ", keys " << kmax << " / " << keys[i] << ", F " << want << " / " << F[i]
        << ", F ratio " << std::max(want, got) / std::min(want, got);
      ties_.push_back(o.str());
      return;
    }
  }
  Floats(f, {&got, 1}, {&want, 1});
}

void AtomsCompare::Groups(const std::string &f, std::span<const identv2::VertexGroup> a,
                          std::span<const identv2::VertexGroup> b)
{
  if (a.size() != b.size())
  {
    return Fail(f,
                "count " + std::to_string(a.size()) + " for " + std::to_string(b.size()));
  }
  for (std::size_t i = 0; i < a.size(); i++)
  {
    Exact(f + ".idx", a[i].idx, b[i].idx);
    Floats(f + ".a", {&a[i].a, 1}, {&b[i].a, 1});
    Floats(f + ".b", {&a[i].b, 1}, {&b[i].b, 1});
    Exact(f + ".sign", a[i].sign, b[i].sign);
    Exact(f + ".soft", a[i].soft, b[i].soft);
  }
}

void AtomsCompare::Record(const std::string &f, const identv2::ChordRecord &a,
                          const identv2::ChordRecord &b)
{
  Floats(f + ".sag", a.sag, b.sag);
  Floats(f + ".b", a.b, b.b);
  Exact(f + ".joint", a.joint, b.joint);
}

// The atoms a per-chain asset holds (res's: asset_layout.RES_VECTORS, groups, the records);
// full: every field of the cut (the stage-A asset).
bool AtomsCompare::Chain(const identv2::ReadingAtoms &got,
                         const identv2::ReadingAtoms &want, bool full, std::size_t k)
{
  chain_ = k;
  failed_.clear();
  Exact("null", got.null, want.null);
  Exact("closed", got.closed, want.closed);
  Floats("T", {&got.T, 1}, {&want.T, 1});
  const std::vector<std::pair<
      std::string, std::pair<const std::vector<double> *, const std::vector<double> *>>>
      vectors = {{"P", {&got.P, &want.P}},
                 {"s", {&got.s, &want.s}},
                 {"phi", {&got.phi, &want.phi}},
                 {"folds", {&got.folds, &want.folds}},
                 {"Fi", {&got.Fi, &want.Fi}},
                 {"Fo", {&got.Fo, &want.Fo}},
                 {"st", {&got.st, &want.st}},
                 {"gV", {&got.gV, &want.gV}},
                 {"PhiV", {&got.PhiV, &want.PhiV}},
                 {"FPhiV", {&got.FPhiV, &want.FPhiV}},
                 {"chain_pts", {&got.chain_pts, &want.chain_pts}},
                 {"vband_pts", {&got.vband_pts, &want.vband_pts}},
                 {"C", {&got.C, &want.C}},
                 {"F_C", {&got.F_C, &want.F_C}}};
  for (const auto &[name, v] : vectors)
  {
    Floats(name, *v.first, *v.second);
  }
  Groups("groups", got.groups, want.groups);
  Record("record_c", got.record_c, want.record_c);
  Record("record", got.record, want.record);
  if (full)
  {
    Full(got, want);
  }
  return failed_.empty();
}

void AtomsCompare::Full(const identv2::ReadingAtoms &got, const identv2::ReadingAtoms &want)
{
  Exact("m_in", got.m_in, want.m_in);
  Floats("c", got.c, want.c);
  Exact("keep_map", got.keep_map, want.keep_map);
  Floats("Fn", got.Fn, want.Fn);
  Floats("phiD", got.phiD, want.phiD);
  Floats("wA", got.wA, want.wA);
  Groups("iso", got.iso, want.iso);
  Exact("chain_g", got.chain_g.size(), want.chain_g.size());
  for (std::size_t i = 0; i < std::min(got.chain_g.size(), want.chain_g.size()); i++)
  {
    const auto &a = got.chain_g[i], &b = want.chain_g[i];
    Exact("chain_g.idx", a.idx, b.idx);
    Exact("chain_g.sign", a.sign, b.sign);
    Floats("chain_g.lo", {&a.lo, 1}, {&b.lo, 1});
    Floats("chain_g.hi", {&a.hi, 1}, {&b.hi, 1});
    Floats("chain_g.peak", {&a.peak, 1}, {&b.peak, 1});
    Floats("chain_g.tot", {&a.tot, 1}, {&b.tot, 1});
    Exact("chain_g.F_pk.none", a.F_pk.has_value(), b.F_pk.has_value());
    Exact("chain_g.F_tot.none", a.F_tot.has_value(), b.F_tot.has_value());
    const double apk = a.F_pk.value_or(0.0), bpk = b.F_pk.value_or(0.0);
    const double ato = a.F_tot.value_or(0.0), bto = b.F_tot.value_or(0.0);
    std::vector<double> pk, Fpk;
    for (const std::size_t g : b.idx)
    {
      if (g < want.PhiV.size() && g < want.FPhiV.size())
      {
        pk.push_back(b.sign * want.PhiV[g]);
        Fpk.push_back(want.FPhiV[g]);
      }
    }
    AtMax("chain_g.F_pk", apk, bpk, pk, Fpk);
    Floats("chain_g.F_tot", {&ato, 1}, {&bto, 1});
  }
  Exact("hulls", got.hulls.size(), want.hulls.size());
  for (std::size_t i = 0; i < std::min(got.hulls.size(), want.hulls.size()); i++)
  {
    Floats("hulls", got.hulls[i], want.hulls[i]);
  }
  Exact("isV", got.isV, want.isV);
  Exact("isV_rec", got.isV_rec, want.isV_rec);
  Exact("hi", got.hi, want.hi);
  Exact("lo", got.lo, want.lo);
  std::vector<double> mC(want.C.size());
  for (std::size_t i = 0; i < mC.size(); i++)
  {
    mC[i] = -want.C[i];
  }
  AtMax("F_Cmax", got.F_Cmax, want.F_Cmax, mC, want.F_C);
  Exact("runs", got.runs.size(), want.runs.size());
  for (std::size_t i = 0; i < std::min(got.runs.size(), want.runs.size()); i++)
  {
    const auto &a = got.runs[i], &b = want.runs[i];
    Exact("runs.cores", a.cores.size(), b.cores.size());
    for (std::size_t j = 0; j < std::min(a.cores.size(), b.cores.size()); j++)
    {
      Floats("runs.cores.a", {&a.cores[j].a, 1}, {&b.cores[j].a, 1});
      Floats("runs.cores.b", {&a.cores[j].b, 1}, {&b.cores[j].b, 1});
      Floats("runs.cores.cmax", {&a.cores[j].cmax, 1}, {&b.cores[j].cmax, 1});
    }
    Exact("runs.full", a.full, b.full);
    Exact("runs.i0", a.i0, b.i0);
    Exact("runs.i1", a.i1, b.i1);
    Floats("runs.gaps_c", a.gaps_c, b.gaps_c);
    RunFactors(a, b, want);
    Exact("runs.jn_in", a.jn_in, b.jn_in);
    Exact("runs.jn_out", a.jn_out, b.jn_out);
  }
}

// A run's cores and gaps on the stations the pinned file read them [10ah:681-701] (its hi
// on the run's stations, its C and F_C) for RULING P2-R12's compare of F_cores and F_gaps.
void AtomsCompare::RunFactors(const identv2::ConcRun &a, const identv2::ConcRun &b,
                              const identv2::ReadingAtoms &want)
{
  const std::size_t ns = want.st.size();
  std::vector<std::size_t> idx;
  for (std::size_t k = b.i0; ns > 0 && b.i0 < ns && b.i1 < ns; k = (k + 1) % ns)
  {
    idx.push_back(k);
    if (k == b.i1)
    {
      break;
    }
  }
  std::vector<std::array<std::size_t, 2>> cores;  // positions in idx
  for (std::size_t j = 0; j < idx.size(); j++)
  {
    if (want.hi[idx[j]] && (j == 0 || !want.hi[idx[j - 1]]))
    {
      cores.push_back({j, j});
    }
    if (want.hi[idx[j]])
    {
      cores.back()[1] = j;
    }
  }
  if (discrete_ || cores.size() != b.F_cores.size() ||
      a.F_cores.size() != b.F_cores.size() || a.F_gaps.size() != b.F_gaps.size() ||
      b.F_gaps.size() + 1 != std::max<std::size_t>(cores.size(), 1))
  {
    Floats("runs.F_cores", a.F_cores, b.F_cores);
    return Floats("runs.F_gaps", a.F_gaps, b.F_gaps);
  }
  auto at = [&](std::size_t p0, std::size_t p1, double sign, auto &keys, auto &F)
  {
    for (std::size_t p = p0; p < p1; p++)
    {
      keys.push_back(sign * want.C[idx[p]]);
      F.push_back(want.F_C[idx[p]]);
    }
  };
  for (std::size_t q = 0; q < cores.size(); q++)
  {
    std::vector<double> keys, F;
    at(cores[q][0], cores[q][1] + 1, 1.0, keys, F);
    AtMax("runs.F_cores", a.F_cores[q], b.F_cores[q], keys, F);
  }
  for (std::size_t q = 0; q < b.F_gaps.size(); q++)
  {
    std::vector<double> keys, F;
    at(cores[q][1] + 1, cores[q + 1][0], -1.0, keys, F);
    AtMax("runs.F_gaps", a.F_gaps[q], b.F_gaps[q], keys, F);
  }
}

// The stage-A guard records per call string (the record test of design note 6.5 (c) and
// G9) as stagea_inputs.py counts guard_r19h._rec's calls: records, values, flips, values
// inside the guard, and the guard values summed (gsum: the per-site guard of record with
// its propagated first-order factor, R19H.A-2; compared to 1e-9 relative, an F's
// tolerance).
struct SiteRecord
{
  long records = 0, values = 0, flips = 0, inside = 0;
  double gsum = 0.0;
};

class SiteCounts : public identv2::GuardSink
{
public:
  std::map<std::string, SiteRecord> counts;
  void OnCall(const identv2::GuardCall &call) override
  {
    auto &c = counts[std::string(call.site.Info().call)];
    for (std::size_t i = 0; i < call.d.size(); i++)
    {
      const double g = (call.g.size() == 1) ? call.g[0] : call.g[i];
      c.inside += call.d[i] <= g;
      c.gsum += g;
    }
    c.records += 1;
    c.values += static_cast<long>(call.d.size());
    c.flips += call.flips;
  }
  void OnHalfTurn(const identv2::HalfTurnCall &) override {}
};

// A chain moved: every coordinate by one ulp up or down (seeded), or rigidly by (dx, dy),
// or mirrored (x -> -x, exact), or read in reverse order.
identv2::StatementChain Moved(const identv2::StatementChain &c, unsigned seed, double dx,
                              double dy, bool mirror, bool reverse)
{
  identv2::StatementChain m = c;
  std::mt19937_64 rng(seed);
  for (std::size_t i = 0; i < m.P.size(); i++)
  {
    const double to = (rng() % 2) ? std::numeric_limits<double>::infinity()
                                  : -std::numeric_limits<double>::infinity();
    m.P[i] = seed ? std::nextafter(m.P[i], to) : m.P[i] + ((i % 2) ? dy : dx);
    m.P[i] = (mirror && i % 2 == 0) ? -m.P[i] : m.P[i];
  }
  if (reverse)
  {
    std::vector<double> Q;
    for (std::size_t k = m.P.size() / 2; k-- > 0;)
    {
      Q.insert(Q.end(), {m.P[2 * k], m.P[2 * k + 1]});
    }
    m.P = std::move(Q);
  }
  return m;
}

// The discrete reading of a mirrored chain against the drawn one: the same nodes, flags,
// runs and record joints, every vertex group's sign flipped.
bool MirrorEqual(const identv2::ReadingAtoms &a, const identv2::ReadingAtoms &m)
{
  bool ok = a.null == m.null && a.folds.size() == m.folds.size() && a.isV == m.isV &&
            a.isV_rec == m.isV_rec && a.hi == m.hi && a.lo == m.lo &&
            a.keep_map == m.keep_map && a.record.joint == m.record.joint &&
            a.groups.size() == m.groups.size() && a.iso.size() == m.iso.size() &&
            a.chain_g.size() == m.chain_g.size() && a.runs.size() == m.runs.size();
  for (std::size_t i = 0; ok && i < a.groups.size(); i++)
  {
    ok = a.groups[i].idx == m.groups[i].idx && a.groups[i].sign == -m.groups[i].sign;
  }
  for (std::size_t i = 0; ok && i < a.runs.size(); i++)
  {
    ok = a.runs[i].i0 == m.runs[i].i0 && a.runs[i].i1 == m.runs[i].i1 &&
         a.runs[i].cores.size() == m.runs[i].cores.size() &&
         a.runs[i].jn_in == m.runs[i].jn_in && a.runs[i].jn_out == m.runs[i].jn_out;
  }
  return ok;
}

// Each chain's '<family>|<case tag>' from <set>-in.index.json (stagea_inputs.py), none when
// the file is absent.
std::vector<std::string> ChainNames(const std::filesystem::path &path)
{
  std::vector<std::string> names;
  std::ifstream in(path);
  if (in.good())
  {
    const auto doc =
        nlohmann::json::parse(in);          // kept: a range-for over a temporary's member
    for (const auto &c : doc.at("chains"))  // would dangle (before C++23)
    {
      names.push_back(c[0].get<std::string>() + "|" + c[1].get<std::string>());
    }
  }
  return names;
}

// Round 19h's named UNPINNED cases (rules19h/PAGE-PINNED.md, G-U31): the 18 needle tips of
// r16_cvertex135 and rv_c135_c90_d6 (their spike cases), whose tip sign (r6:52 / 55) sets
// the S-FOLD bit at the tip, which flips under one-ulp moves: read as unpinned.
bool NeedleTip(const std::string &name)
{
  return (name.starts_with("r16_cvertex135|") || name.starts_with("rv_c135_c90_d6|")) &&
         name.find("-spike") != std::string::npos;
}

// The sets of PALACE_IDV2_STAGE_A: every <set>-in.npz with its asset <set>-a.npz (every
// atom) or <set>-r.npz (the atoms res holds); with a prefix, the sets whose name has it.
std::vector<std::pair<std::string, std::filesystem::path>>
StageASets(const char *dir, const std::string &prefix = "")
{
  std::vector<std::pair<std::string, std::filesystem::path>> sets;
  for (const auto &e : std::filesystem::directory_iterator(dir))
  {
    const std::string name = e.path().filename().string();
    if (name.starts_with(prefix) && name.ends_with("-in.npz"))
    {
      sets.emplace_back(name.substr(0, name.size() - 7), e.path().parent_path());
    }
  }
  std::sort(sets.begin(), sets.end());
  return sets;
}

// conc_sum's FULL form (every spread node at every station, nodes period by period), as
// ConcSum read it before ruling P2-R16's window: the windowed form's reference. This unit
// is compiled with contraction on: its one product feeding a sum (j T) is exact here.
std::vector<double> ConcSumFull(const identv2::Guard &guard, std::span<const double> s,
                                std::span<const double> a, std::span<const double> w,
                                double h, bool closed, double T, std::span<const double> q)
{
  const auto box = guard.Cmp(identv2::sites_statement::k10a_491_10, identv2::Operand(w),
                             identv2::CmpOp::kGt, 0.0);
  std::vector<double> point_a(a.size()), xs, xa, xw;
  double wmax = 0.0;
  for (std::size_t i = 0; i < a.size(); i++)
  {
    point_a[i] = box[i] ? 0.0 : a[i];
    wmax = box[i] ? std::max(wmax, w[i]) : wmax;
  }
  std::vector<double> out = identv2::HatSum(s, point_a, h, closed, T)(q);
  const double st = h / std::sqrt(2.0);
  const long k = closed ? static_cast<long>(std::ceil((2 * st + wmax) / T)) + 1 : 0;
  REQUIRE(k <= 2);
  for (long j = -k; j <= k; j++)
  {
    for (std::size_t i = 0; i < s.size(); i++)
    {
      if (box[i])
      {
        const double x0 = closed ? s[i] + static_cast<double>(j) * T : s[i];
        for (std::size_t m = 0; m < q.size(); m++)
        {
          out[m] = out[m] + a[i] *
                                (identv2::BSplineCdf(q[m] - x0 + w[i], st) -
                                 identv2::BSplineCdf(q[m] - x0 - w[i], st)) /
                                (2 * w[i]);
        }
      }
    }
  }
  return out;
}

}  // namespace

TEST_CASE("IdentificationV2 statement concentration sum is conc_sum's",
          "[identificationv2][Serial]")
{
  std::ifstream in(std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2" /
                   "statement" / "kernel-cases.json");
  REQUIRE(in.good());
  const auto doc = nlohmann::json::parse(in);
  for (const std::string name : {"loop", "open"})
  {
    INFO(name);
    const auto &c = doc.at("cases").at(name);
    const identv2::Guard guard(
        std::strtod(c.at("X").at("hex").get<std::string>().c_str(), nullptr));
    const double T = std::strtod(c.at("T").at("hex").get<std::string>().c_str(), nullptr);
    const auto s = Hexes(c.at("s")), phi = Hexes(c.at("phi")), w = Hexes(c.at("w"));
    const auto q = Hexes(c.at("q")), want = Hexes(c.at("conc"));
    const auto got = identv2::ConcSum(guard, s, phi, w, 2 * 1.9, name == "loop", T)(q);
    REQUIRE(got.size() == want.size());
    for (std::size_t k = 0; k < q.size(); k++)
    {
      // the one sum rule of round 19i within 1e-14 of the 19h file's numpy-order value
      CHECK(std::abs(got[k] - want[k]) <= 1e-14 * (1.0 + std::abs(want[k])));
    }
  }
}

// Round 19i's a2 (R19I-R5; the 19h case of the exact tie moves by it): stage A's factor at
// an extremum of keys is the largest F among the stations within their OWN guard of the
// extremum (one ulp off ties; signed zeros tie); a station farther than its own guard does
// not, whatever the others' guards.
TEST_CASE("IdentificationV2 statement factor at an extremum reads each station's own guard",
          "[identificationv2][Serial]")
{
  const identv2::Guard guard(100.0);
  const auto kA = identv2::GuardKind::kA;
  const std::vector<double> F = {5.0, 2.0, 7.0, 4.0, 9.0};
  const std::vector<double> high = {1.0, 3.0, 2.0, 3.0, std::nextafter(3.0, 0.0)};
  const std::vector<double> low = {2.0, -1.0, 0.5, -1.0, std::nextafter(-1.0, 0.0)};
  CHECK(identv2::FactorAtMaximum(guard, kA, high, F) == 9.0);
  CHECK(identv2::FactorAtMinimum(guard, kA, low, F) == 9.0);
  const std::vector<double> zeros = {0.0, -0.0, 1.0}, zeros_low = {0.0, -0.0, -1.0};
  const std::vector<double> F3 = {5.0, 2.0, 7.0};
  CHECK(identv2::FactorAtMaximum(guard, kA, zeros_low, F3) == 5.0);
  CHECK(identv2::FactorAtMinimum(guard, kA, zeros, F3) == 5.0);
  // d between the guard of F = 3 and that of F = 100: only the second station ties
  const double g3 = guard.Raised(kA, guard.Of(kA), 3.0);
  const double g100 = guard.Raised(kA, guard.Of(kA), 100.0);
  const double d = 0.5 * g100;
  REQUIRE(d > 2.0 * g3);
  const std::vector<double> two = {3.0, 3.0 - d};
  CHECK(identv2::FactorAtMaximum(guard, kA, two, std::vector<double>{0.5, 3.0}) == 0.5);
  CHECK(identv2::FactorAtMaximum(guard, kA, two, std::vector<double>{0.5, 100.0}) == 100.0);
}

// Ruling P2-R16: ConcSum's windowed form = the full form bit for bit, both sum orders, on
// the kernel cases and on a long chain read closed and open (stations on the supports'
// edges).
TEST_CASE(
    "IdentificationV2 statement concentration sum's window is the full form bit for bit",
    "[identificationv2][Serial]")
{
  const auto same = [](const identv2::Guard &guard, const std::vector<double> &s,
                       const std::vector<double> &a, const std::vector<double> &w,
                       bool closed, double T, const std::vector<double> &q)
  {
    {
      const auto got = identv2::ConcSum(guard, s, a, w, 2 * 1.9, closed, T)(q);
      const auto want = ConcSumFull(guard, s, a, w, 2 * 1.9, closed, T, q);
      REQUIRE(got.size() == want.size());
      std::size_t differ = 0;
      for (std::size_t m = 0; m < q.size(); m++)
      {
        differ +=
            std::bit_cast<std::uint64_t>(got[m]) != std::bit_cast<std::uint64_t>(want[m]);
      }
      CHECK(differ == 0);
    }
  };
  std::ifstream in(std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2" /
                   "statement" / "kernel-cases.json");
  REQUIRE(in.good());
  const auto doc = nlohmann::json::parse(in);
  for (const std::string name : {"loop", "open"})
  {
    INFO(name);
    const auto &c = doc.at("cases").at(name);
    const identv2::Guard guard(
        std::strtod(c.at("X").at("hex").get<std::string>().c_str(), nullptr));
    same(guard, Hexes(c.at("s")), Hexes(c.at("phi")), Hexes(c.at("w")), name == "loop",
         std::strtod(c.at("T").at("hex").get<std::string>().c_str(), nullptr),
         Hexes(c.at("q")));
  }
  // A long chain: 200 nodes on T = 500 um, point and spread nodes of four widths, signed
  // and zero amplitudes; stations every 0.1 um past both ends and on the supports' edges
  // (and one ulp either side); read closed and open.
  const double T = 500.0, r = 2 * (2 * 1.9) / std::sqrt(2.0);
  std::vector<double> s, a, w, q;
  for (int i = 0; i < 200; i++)
  {
    s.push_back(2.5 * i + 0.4 * std::sin(1.3 * i));
    a.push_back(i % 7 == 0 ? 0.0 : std::sin(0.7 * i));
    w.push_back(std::array{0.0, 0.3, 1.7, 6.0, 0.0}[i % 5]);
  }
  for (int m = -200; m <= 5200; m++)
  {
    q.push_back(0.1 * m);
  }
  for (std::size_t i = 0; i < s.size(); i++)
  {
    for (const double x :
         {s[i] - r - w[i], s[i] + r + w[i], s[i] - r - 6.0, s[i] + r + 6.0})
    {
      q.insert(q.end(), {std::nextafter(x, -1e9), x, std::nextafter(x, 1e9)});
    }
  }
  same(identv2::Guard(T), s, a, w, true, T, q);
  same(identv2::Guard(T), s, a, w, false, T, q);
}

namespace
{

// THE STAGE-A GATE OF ONE SET (base / set-in.npz): StageA on every chain against the set's
// asset, set-a.npz (dump_stage_a.py: every atom) or set-r.npz (dump_chain_reading.py: the
// atoms res holds), compared as AtomsCompare does; a summary warned; the C++ atoms written
// under out / set when out is given. Returns the factors taken at a tie (ruling P2-R12).
std::size_t StageAGateSet(const std::string &set, const std::filesystem::path &base,
                          const char *out)
{
  const bool full = std::filesystem::exists(base / (set + "-a.npz"));
  const auto inputs = StageAInputs(identv2::io::ReadColumns(base / (set + "-in.npz")));
  std::vector<identv2::ReadingAtoms> want;
  if (full)
  {
    want = identv2::io::AtomsFromColumns(identv2::io::ReadColumns(base / (set + "-a.npz")));
  }
  else
  {
    for (auto &r : identv2::io::ReadingsFromColumns(
             identv2::io::ReadColumns(base / (set + "-r.npz"))))
    {
      want.push_back(std::move(r.atoms));
    }
  }
  REQUIRE(want.size() == inputs.size());
  AtomsCompare cmp(1e-7);
  std::vector<identv2::ReadingAtoms> got;
  std::size_t equal = 0;
  for (std::size_t k = 0; k < inputs.size(); k++)
  {
    const identv2::Guard guard(inputs[k].X);
    got.push_back(identv2::StageA(guard, inputs[k].chain));
    equal += cmp.Chain(got.back(), want[k], full, k);
  }
  std::ostringstream summary;
  summary.precision(3);
  summary << "stage A " << set << (full ? " (every atom)" : " (res's atoms)") << ": "
          << equal << " of " << inputs.size() << " chains equal; largest key difference "
          << cmp.MaxKey() << ", largest factor difference (relative) " << cmp.MaxFactor()
          << "; factors at a tie of their keys (ruling P2-R12) " << cmp.Ties().size();
  for (const auto &[field, n] : cmp.Fails())
  {
    summary << "; " << field << " " << n;
  }
  for (const auto &tie : cmp.Ties())
  {
    summary << "; tie: " << tie;
  }
  WARN(summary.str());
  for (const auto &line : cmp.First())
  {
    UNSCOPED_INFO(line);
  }
  CHECK(equal == inputs.size());
  if (out)
  {
    identv2::io::WriteColumns(std::filesystem::path(out) / set,
                              identv2::io::AtomsColumns(got));
  }
  return cmp.Ties().size();
}

}  // namespace

TEST_CASE("IdentificationV2 statement stage A reads the pinned file's stage-A atoms",
          "[identificationv2][Serial]")
{
  // PALACE_IDV2_STAGE_A: a directory of <set>-in.npz (stagea_inputs.py) beside the assets
  // of the same set, <set>-a.npz or <set>-r.npz (StageAGateSet); deflated members need a
  // build with zlib (else a directory of .npy). PALACE_IDV2_STAGE_A_OUT: where the C++
  // atoms of each set are written (io::AtomsColumns) for compare_chain_reading.py and the
  // byte compare of two builds.
  const char *dir = std::getenv("PALACE_IDV2_STAGE_A");
  if (!dir)
  {
    SKIP("Set PALACE_IDV2_STAGE_A to a directory of stage-A inputs and assets to run it");
  }
  const auto sets = StageASets(dir);
  REQUIRE(!sets.empty());
  for (const auto &[set, base] : sets)
  {
    StageAGateSet(set, base, std::getenv("PALACE_IDV2_STAGE_A_OUT"));
  }
}

namespace
{

// THE GUARD RECORDS OF ONE SET (base / set-sites.jsonl, stagea_inputs.py --sites): per
// chain and call string the records, values and flips of the pinned file's stage A, which
// the C++ must make; the values inside the guard are counted and listed (equal but for
// values within the arithmetic bound of the guard's edge, design note 6.5 (c)). A set
// without its records is passed over.
void StageARecordsSet(const std::string &set, const std::filesystem::path &base)
{
  std::ifstream lines(base / (set + "-sites.jsonl"));
  if (!lines.good())
  {
    return;
  }
  const auto inputs = StageAInputs(identv2::io::ReadColumns(base / (set + "-in.npz")));
  std::set<std::string> sites, bad;
  std::vector<std::string> first_bad;  // the first bad chain of each site
  std::size_t k = 0, equal = 0, inside = 0;
  for (std::string line; std::getline(lines, line); k++)
  {
    const auto rec = nlohmann::json::parse(line);
    REQUIRE(rec.at("k").get<std::size_t>() == k);
    SiteCounts sink;
    const identv2::Guard guard(inputs.at(k).X, &sink);
    identv2::StageA(guard, inputs[k].chain);
    std::map<std::string, SiteRecord> want;
    for (const auto &[site, v] : rec.at("s").items())
    {
      want[site] = {v[0].get<long>(), v[1].get<long>(), v[2].get<long>(), v[3].get<long>(),
                    (v.size() > 4 && !v[4].is_null()) ? v[4].get<double>() : std::nan("")};
    }
    bool same = true;
    for (const auto &[site, w] : want)
    {
      sites.insert(site);
      const auto it = sink.counts.find(site);
      const SiteRecord g = (it == sink.counts.end()) ? SiteRecord{} : it->second;
      const bool gs = std::isnan(w.gsum) || g.gsum == w.gsum ||
                      std::abs(g.gsum - w.gsum) <= 1e-9 * std::abs(w.gsum);
      const bool ok =
          g.records == w.records && g.values == w.values && g.flips == w.flips && gs;
      inside += (g.inside != w.inside);
      if (!ok && bad.insert(site).second)
      {
        std::ostringstream o;
        o << "chain " << k << " site " << site << ": " << g.records << " " << g.values
          << " " << g.flips << " " << g.gsum << " for " << w.records << " " << w.values
          << " " << w.flips << " " << w.gsum;
        first_bad.push_back(o.str());
      }
      same = same && ok;
    }
    for (const auto &[site, g] : sink.counts)
    {
      if (!want.count(site) && bad.insert(site).second)
      {
        first_bad.push_back("chain " + std::to_string(k) + " site " + site + ": " +
                            std::to_string(g.records) + " records for 0");
      }
      same = same && want.count(site);
      sites.insert(site);
    }
    equal += same;
  }
  REQUIRE(k == inputs.size());
  for (const auto &line : first_bad)  // kept until here: a passing REQUIRE drops an info
  {
    UNSCOPED_INFO(line);
  }
  CHECK(bad.empty());
  WARN("stage A's guard records "
       << set << ": " << equal << " of " << k << " chains equal; sites equal "
       << sites.size() - bad.size() << " of " << sites.size() << "; " << inside
       << " (chain, site) inside-guard counts differ");
}

}  // namespace

TEST_CASE("IdentificationV2 statement stage A makes the pinned file's guard records",
          "[identificationv2][Serial]")
{
  // PALACE_IDV2_STAGE_A's <set>-sites.jsonl beside its inputs (StageARecordsSet).
  const char *dir = std::getenv("PALACE_IDV2_STAGE_A");
  if (!dir)
  {
    SKIP("Set PALACE_IDV2_STAGE_A to a directory of stage-A inputs and records to run it");
  }
  for (const auto &[set, base] : StageASets(dir))
  {
    StageARecordsSet(set, base);
  }
}

// THE ALWAYS-RUN STAGE-A GATE (rulings P2-R18, P2-R22): the in-tree fixture stagea-* (the
// review's four families map12_arm_end_d3, map12_loop_p10, r16_cvertex135, f17_c170_r2 by
// stagea_inputs.py --fixture's rule; every member stored, so read on any build) read as the
// lane's gate reads the ten sets: every stage-A field (the ties of P2-R12 counted) and the
// guard records.
TEST_CASE("IdentificationV2 statement stage A reads the in-tree fixture as the pinned file",
          "[identificationv2][Serial]")
{
  const auto dir =
      std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "statement";
  const auto sets = StageASets(dir.c_str(), "stagea-");
  REQUIRE(sets.size() == 5);  // att and r18: one chain each (the gate's), map, r16, r17
  std::size_t ties = 0;
  for (const auto &[set, base] : sets)
  {
    REQUIRE(std::filesystem::exists(base / (set + "-sites.jsonl")));
    ties += StageAGateSet(set, base, nullptr);
    StageARecordsSet(set, base);
  }
  WARN("stage A on the in-tree fixture: factors at a tie of their keys " << ties);
}

TEST_CASE("IdentificationV2 statement stage A keeps its discrete fields under input moves",
          "[identificationv2][Serial]")
{
  // Design note 6.7 (iii), G10 and the brief: on PALACE_IDV2_STAGE_A's chains, stage A's
  // DISCRETE fields (the compare's discrete exact, a float field by its size) under every
  // coordinate moved by one ulp (three seeds), and under a rigid shift by (+0.25, -0.125)
  // um read in the same guard domain X, equal the unmoved C++ reading; mirrored (exact) the
  // same with every group's sign flipped; reversed, the same S-FOLD count (G10's field of
  // stage A) while the counts of groups, vertex nodes and runs are listed only (the pinned
  // statement states no reversal invariance: R19H.A-5; check R reads outside bands).
  // Counted per set; every one must hold, but round 19h's named
  // UNPINNED needle tips (NeedleTip): their S-FOLD bit is not compared, its moves counted.
  const char *dir = std::getenv("PALACE_IDV2_STAGE_A");
  if (!dir)
  {
    SKIP("Set PALACE_IDV2_STAGE_A to a directory of stage-A inputs to run it");
  }
  for (const auto &[set, base] : StageASets(dir))
  {
    const auto inputs = StageAInputs(identv2::io::ReadColumns(base / (set + "-in.npz")));
    const auto names = ChainNames(base / (set + "-in.index.json"));
    AtomsCompare cmp(0.0, true);
    std::size_t moved = 0, shift = 0, mirrored = 0, reversed = 0, reversed_folds = 0,
                tip_folds = 0;
    std::map<std::string, std::size_t> reversed_differ;
    std::vector<std::string> bad;
    for (std::size_t k = 0; k < inputs.size(); k++)
    {
      const auto &[chain, X] = inputs[k];
      const identv2::Guard guard(X);
      const auto a = identv2::StageA(guard, chain);
      const bool tip = k < names.size() && NeedleTip(names[k]);
      auto same = [&](identv2::ReadingAtoms m)
      {
        tip_folds += tip && m.folds.size() != a.folds.size();
        m.folds = tip ? a.folds : m.folds;
        return cmp.Chain(m, a, true, k);
      };
      const bool sh =
          same(identv2::StageA(guard, Moved(chain, 0, 0.25, -0.125, false, false)));
      bool ok = true;
      for (unsigned seed : {1u, 2u, 3u})
      {
        ok = same(identv2::StageA(guard, Moved(chain, seed, 0, 0, false, false))) && ok;
      }
      moved += ok;
      shift += sh;
      if (!(ok && sh) && bad.size() < 32)
      {
        bad.push_back(std::to_string(k) + (ok ? " (shift)" : " (ulp)") +
                      (k < names.size() ? " " + names[k] : ""));
      }
      mirrored +=
          MirrorEqual(a, identv2::StageA(guard, Moved(chain, 0, 0, 0, true, false)));
      const auto r = identv2::StageA(guard, Moved(chain, 0, 0, 0, false, true));
      const std::map<std::string, bool> rev = {
          {"null", r.null == a.null},
          {"folds", r.folds.size() == a.folds.size()},
          {"groups", r.groups.size() == a.groups.size()},
          {"iso", r.iso.size() == a.iso.size()},
          {"isV", std::count(r.isV.begin(), r.isV.end(), 1) ==
                      std::count(a.isV.begin(), a.isV.end(), 1)},
          {"runs", r.runs.size() == a.runs.size()}};
      bool same_rev = true;
      for (const auto &[field, eq] : rev)
      {
        reversed_differ[field] += !eq;
        same_rev = same_rev && eq;
      }
      reversed += same_rev;
      reversed_folds += rev.at("folds") && rev.at("null");
    }
    std::ostringstream summary;
    summary << "stage A moves " << set << ": ulp " << moved << ", shift " << shift
            << ", mirror " << mirrored << ", reverse " << reversed << " of "
            << inputs.size() << " chains; the needle tips' S-FOLD moved " << tip_folds
            << " times; reversed with the same S-FOLD count " << reversed_folds;
    for (const auto &[field, n] : reversed_differ)
    {
      summary << (n ? "; reversed, " + field + " count differs " + std::to_string(n) : "");
    }
    for (const auto &[field, n] : cmp.Fails())
    {
      summary << "; " << field << " " << n;
    }
    for (const auto &b : bad)
    {
      summary << "; moved: chain " << b;
    }
    WARN(summary.str());
    for (const auto &line : cmp.First())
    {
      UNSCOPED_INFO(line);
    }
    CHECK(moved == inputs.size());
    CHECK(shift == inputs.size());
    CHECK(mirrored == inputs.size());
    CHECK(reversed_folds == inputs.size());
  }
}

// Round 19i's form e (items 10, 16; site 10a:649:e): stage A's vertex groups and isolated
// sharp nodes are ordered by their start a; two whose a lie within the L guard of each
// other are ordered by their stated keys (soft, b), not by a's last bits; farther apart, by
// a.
TEST_CASE("IdentificationV2 statement vertex groups tied in a read by their stated keys",
          "[identificationv2][Serial]")
{
  const identv2::Guard guard(100.0);
  const double g = guard.Of(identv2::GuardKind::kL);
  for (const double d : {0.5 * g, 4.0 * g})
  {
    INFO("the groups' starts " << d / g << " guards apart");
    identv2::ReadingAtoms atoms;
    atoms.s = {0.0, 1.0, 2.0, 3.0};
    atoms.groups = {{{2}, 1.0 + d, 1.5, 1.0, false}};
    atoms.iso = {{{1}, 1.0, 1.2, 1.0, true}};
    identv2::JoinGroups(guard, atoms);
    REQUIRE(atoms.groups.size() == 2);
    const bool tied = d < g;
    CHECK(atoms.groups[0].soft == !tied);
    CHECK(atoms.groups[1].soft == tied);
    CHECK(atoms.isV == std::vector<std::uint8_t>{0, 1, 1, 0});
  }
}
