// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// IDENTIFICATION v2, PACKAGE P2, STAGE B's TEST HELPERS (worker B; ruling P2-R18), shared
// by stage B's unit cases and the developer bridge (bridge.cpp): the per-chain and
// per-point compare, read()'s per-point columns and the guard's per-site tally. Test-only,
// never installed.

#ifndef PALACE_TEST_UNIT_STAGEB_TESTING_HPP
#define PALACE_TEST_UNIT_STAGEB_TESTING_HPP

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <functional>
#include <limits>
#include <map>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>
#include "identificationv2statementio.hpp"
#include "models/identificationv2guard.hpp"
#include "models/identificationv2statement.hpp"

namespace palace::identv2::stagebtest
{

// A factor column of the per-chain compare: its last name part starts with 'F' (the part
// before '.none' for an optional's flags); '.off' and '.none' columns are discrete.
inline bool IsFactor(const std::string &name)
{
  const bool none = name.ends_with(".none");
  const std::string stem = none ? name.substr(0, name.size() - 5) : name;
  const std::string last =
      stem.substr(stem.rfind('.') == std::string::npos ? 0 : stem.rfind('.') + 1);
  return last.starts_with("F") && !none && !name.ends_with(".off");
}

// THE COMPARE (compare_chain_reading.py's rule; design note G13): every column of ref
// present in got with its dtype and shape; discrete columns exact; a factor within 1e-9
// relative; any other float within tau; NaN where NaN. The names of the columns that
// differ. The per-point fields (gate_wrappers.py golden) take the same rule: no factor.
inline std::vector<std::string> ColumnsDiffer(const io::Columns &ref,
                                              const io::Columns &got, double tau)
{
  std::vector<std::string> bad;
  for (const auto &[name, a] : ref)
  {
    const auto it = got.find(name);
    if (it == got.end() || it->second.descr != a.descr || it->second.shape != a.shape ||
        it->second.data.size() != a.data.size() ||
        (a.descr != "<f8" && it->second.data != a.data))
    {
      bad.push_back(name);
      continue;
    }
    const std::size_t n = (a.descr == "<f8") ? a.data.size() / sizeof(double) : 0;
    std::vector<double> x(n), y(n);
    std::memcpy(x.data(), a.data.data(), n * sizeof(double));
    std::memcpy(y.data(), it->second.data.data(), n * sizeof(double));
    for (std::size_t i = 0; i < n; i++)
    {
      const double lim =
          IsFactor(name) ? 1e-9 * std::max(std::abs(x[i]), std::abs(y[i])) : tau;
      if (!(x[i] == y[i] || (std::isnan(x[i]) && std::isnan(y[i])) ||
            std::abs(x[i] - y[i]) <= lim))
      {
        bad.push_back(name);
        break;
      }
    }
  }
  return bad;
}

// THE GUARD'S RECORD PER SITE (GUARD19H_RECORD's tally [Gh:323-386] in C++, design note
// G9): per call string the calls holding a finite value of a positive guard, those values,
// the values inside the guard (margin / guard <= 1), the values flipped and the smallest
// margin / guard; as rules19h/DECISIONS-r19h.tsv counts them.
class SiteTally : public GuardSink
{
public:
  struct Row
  {
    long calls = 0, values = 0, inside = 0, flipped = 0, raised = 0;
    double min_q = std::numeric_limits<double>::infinity(), max_raise = 1.0;
  };
  std::map<std::string, Row> rows;
  void OnCall(const GuardCall &c) override
  {
    Raise(c);
    long n = 0, in = 0;
    double mq = std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < c.d.size(); i++)
    {
      const double g = c.g[c.g.size() == 1 ? 0 : i];
      if (std::isfinite(c.d[i]) && g > 0)
      {
        n++;
        in += (c.d[i] / g <= 1.0) ? 1 : 0;
        mq = std::min(mq, c.d[i] / g);
      }
    }
    if (n == 0)
    {
      return;
    }
    auto &r = rows[std::string(c.site.Info().call)];
    r.calls++;
    r.values += n;
    r.inside += in;
    r.flipped += c.flips;
    r.min_q = std::min(r.min_q, mq);
  }
  void OnHalfTurn(const HalfTurnCall &) override {}

private:
  // _rec_raise [Gh:365-380]: the largest raise g / g0 and the values inside g but not g0.
  void Raise(const GuardCall &c)
  {
    for (std::size_t i = 0; i < c.d.size() && !c.g0.empty(); i++)
    {
      const std::size_t j = (c.g.size() == 1) ? 0 : i, j0 = (c.g0.size() == 1) ? 0 : i;
      if (std::isfinite(c.d[i]) && c.g0[j0] > 0)
      {
        auto &r = rows[std::string(c.site.Info().call)];
        r.max_raise = std::max(r.max_raise, c.g[j] / c.g0[j0]);
        r.raised += (c.d[i] <= c.g[j] && c.d[i] > c.g0[j0]) ? 1 : 0;
      }
    }
  }
};

// A column of typed values (descr: numpy's, little-endian).
template <typename T>
inline npy::NpyArray Typed(const char *descr, const std::vector<T> &v)
{
  npy::NpyArray a;
  a.descr = descr;
  a.shape = {v.size()};
  a.data.assign(reinterpret_cast<const char *>(v.data()), v.size() * sizeof(T));
  return a;
}

// One chain's per-point reading appended to the set's.
inline void AppendPoints(PointReading &all, const PointReading &r)
{
  const auto add = [](auto &to, const auto &from)
  { to.insert(to.end(), from.begin(), from.end()); };
  add(all.code, r.code);
  add(all.theta, r.theta);
  add(all.L, r.L);
  add(all.nsub, r.nsub);
  add(all.kR, r.kR);
  add(all.band, r.band);
  add(all.mask, r.mask);
  add(all.coarse, r.coarse);
  add(all.poly, r.poly);
  add(all.tail, r.tail);
  add(all.tail_cls, r.tail_cls);
}

// The per-point columns (tail_cls as its TailCode; off the chains' CSR).
inline io::Columns PointColumns(const PointReading &all,
                                const std::vector<std::int64_t> &off)
{
  std::vector<std::int8_t> tc;
  for (const auto t : all.tail_cls)
  {
    tc.push_back(static_cast<std::int8_t>(t));
  }
  return {{"code", Typed("|i1", all.code)}, {"theta", Typed("<f8", all.theta)},
          {"L", Typed("<f8", all.L)},       {"nsub", Typed("<i4", all.nsub)},
          {"kR", Typed("<f8", all.kR)},     {"band", Typed("|u1", all.band)},
          {"mask", Typed("<u4", all.mask)}, {"coarse", Typed("|u1", all.coarse)},
          {"poly", Typed("|u1", all.poly)}, {"tail", Typed("|u1", all.tail)},
          {"tail_cls", Typed("|i1", tc)},   {"off", Typed("<i8", off)}};
}

// THE PER-POINT READING (design note 9.2, G1): a stage-A asset's chains through stage B,
// each read at its points ('q' with its CSR 'q.off': the harness's design points on the
// reading arclength, gate_wrappers.py points, or stage B's fixture, stageb_fixture.py);
// per point read()'s fields, chains in order; the guard's calls go to sink; prepare (if
// given) edits each chain's atoms before StageB.
inline io::Columns ReadOfAsset(const fs::path &path, const fs::path &points,
                               std::size_t &chains, GuardSink *sink = nullptr,
                               const std::function<void(ReadingAtoms &)> &prepare = nullptr)
{
  auto in = io::StageAFromColumns(io::ReadColumns(path));
  const auto pc = io::ReadColumns(points);
  const auto q = npy::Float64Values(pc.at("q"));
  std::vector<std::int64_t> off(in.size() + 1, 0);
  if (pc.at("q.off").data.size() != off.size() * sizeof(std::int64_t))
  {
    throw std::runtime_error("ReadOfAsset: the points' CSR is not the asset's chains'");
  }
  std::memcpy(off.data(), pc.at("q.off").data.data(), off.size() * sizeof(std::int64_t));
  PointReading all;
  for (std::size_t k = 0; k < in.size(); k++)
  {
    if (prepare)
    {
      prepare(in[k].atoms);
    }
    const Guard guard(in[k].X, sink);
    const auto res = StageB(guard, std::move(in[k].atoms), in[k].others, in[k].metal_left);
    const std::span<const double> qk(q.data() + off[k], q.data() + off[k + 1]);
    AppendPoints(all, Read(guard, res, qk));
  }
  chains = in.size();
  return PointColumns(all, off);
}

}  // namespace palace::identv2::stagebtest

#endif  // PALACE_TEST_UNIT_STAGEB_TESTING_HPP
