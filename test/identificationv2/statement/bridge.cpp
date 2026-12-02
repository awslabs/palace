// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// THE BRIDGE FOR THE SUITE (identification v2, package P2; design note 9.2): a developer
// test executable, built with the unit tests and never installed. It reads a family's
// chains in the bridge's form (test/unit/identificationv2statementio.hpp, FamilyCases:
// binary64 P, closed, X, R, optional fixed and metal_left) and puts them through the
// product's exact filter. The statement's path and the golden layout's writer are stage
// B6's.
//   palace-idv2-bridge filter <family .npz or directory of .npy> <out dir>
// writes per chain <case>#<k>__kept ('<i8', the kept raw indices) and <case>#<k>__Pk
// ('<f8', the kept rows x, y flattened) as .npy files, and one line per family to stdout.

#include <cmath>
#include <cstdint>
#include <cstring>
#include <exception>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <span>
#include <string>
#include <vector>
#include "identificationv2statementio.hpp"

using namespace palace;

namespace
{

// The family's chains through the filter, as columns of the out directory.
identv2::io::Columns FilterFamily(const identv2::io::Columns &family, std::size_t &chains)
{
  identv2::io::Columns out;
  for (const auto &fc : identv2::io::FamilyCases(family))
  {
    for (std::size_t k = 0; k < fc.kept.size(); k++)
    {
      const std::string c = fc.name + "#" + std::to_string(k);
      const std::vector<std::int64_t> kept(fc.kept[k].begin(), fc.kept[k].end());
      npy::NpyArray a;
      a.descr = "<i8";
      a.shape = {kept.size()};
      a.data.assign(reinterpret_cast<const char *>(kept.data()),
                    kept.size() * sizeof(std::int64_t));
      out[c + "__kept"] = std::move(a);
      out[c + "__Pk"] = npy::Float64Array({kept.size(), 2}, fc.input.chains[k].P);
      chains++;
    }
  }
  return out;
}

// An asset read into the structs (r: ChainReading, a: the stage-A chains) and written back.
identv2::io::Columns AssetRoundTrip(char kind, const std::string &path, std::size_t &chains)
{
  const auto columns = identv2::io::ReadColumns(path);
  if (kind == 'a')
  {
    const auto a = identv2::io::StageAFromColumns(columns);
    chains = a.size();
    return identv2::io::StageAColumns(a);
  }
  const auto r = identv2::io::ReadingsFromColumns(columns);
  chains = r.size();
  return identv2::io::ReadingColumns(r);
}

// A stage-A asset's chains through STAGE B (B's feed until stage A's code exists, design
// note 11.5): per chain a Guard on the asset's X, StageB on its atoms, context nodes and
// metal_left; the readings as the per-chain asset's columns.
identv2::io::Columns StageBOfAsset(const std::string &path, std::size_t &chains)
{
  auto in = identv2::io::StageAFromColumns(identv2::io::ReadColumns(path));
  std::vector<identv2::ChainReading> out;
  out.reserve(in.size());
  for (auto &c : in)
  {
    const identv2::Guard guard(c.X);
    out.push_back(identv2::StageB(guard, std::move(c.atoms), c.others, c.metal_left));
  }
  chains = out.size();
  return identv2::io::ReadingColumns(out);
}

// THE GUARD'S RECORD PER SITE (GUARD19H_RECORD's tally [Gh:323-386] in C++, design note
// G9): per call string the calls holding a finite value of a positive guard, those values,
// the values inside the guard (margin / guard <= 1), the values flipped and the smallest
// margin / guard; as rules19h/DECISIONS-r19h.tsv counts them.
class SiteTally : public identv2::GuardSink
{
public:
  struct Row
  {
    long calls = 0, values = 0, inside = 0, flipped = 0, raised = 0;
    double min_q = std::numeric_limits<double>::infinity(), max_raise = 1.0;
  };
  std::map<std::string, Row> rows;
  void OnCall(const identv2::GuardCall &c) override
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
  void OnHalfTurn(const identv2::HalfTurnCall &) override {}

private:
  // _rec_raise [Gh:365-380]: the largest raise g / g0 and the values inside g but not g0.
  void Raise(const identv2::GuardCall &c)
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
npy::NpyArray Typed(const char *descr, const std::vector<T> &v)
{
  npy::NpyArray a;
  a.descr = descr;
  a.shape = {v.size()};
  a.data.assign(reinterpret_cast<const char *>(v.data()), v.size() * sizeof(T));
  return a;
}

// One chain's per-point reading appended to the set's.
void AppendPoints(identv2::PointReading &all, const identv2::PointReading &r)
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
identv2::io::Columns PointColumns(const identv2::PointReading &all,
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
// each read at its points ('q' with its CSR 'q.off', the harness's design points on the
// reading arclength, gate_wrappers.py points); per point read()'s fields, chains in order.
identv2::io::Columns ReadOfAsset(const std::string &path, const std::string &points,
                                 std::size_t &chains, identv2::GuardSink *sink = nullptr)
{
  auto in = identv2::io::StageAFromColumns(identv2::io::ReadColumns(path));
  const auto pc = identv2::io::ReadColumns(points);
  const auto q = npy::Float64Values(pc.at("q"));
  std::vector<std::int64_t> off(in.size() + 1, 0);
  std::memcpy(off.data(), pc.at("q.off").data.data(), off.size() * sizeof(std::int64_t));
  identv2::PointReading all;
  for (std::size_t k = 0; k < in.size(); k++)
  {
    const identv2::Guard guard(in[k].X, sink);
    const auto res =
        identv2::StageB(guard, std::move(in[k].atoms), in[k].others, in[k].metal_left);
    const std::span<const double> qk(q.data() + off[k], q.data() + off[k + 1]);
    AppendPoints(all, identv2::Read(guard, res, qk));
  }
  chains = in.size();
  return PointColumns(all, off);
}

}  // namespace

int main(int argc, char *argv[])
{
  const std::string mode = (argc > 1) ? argv[1] : "";
  if (!((argc == 4 && (mode == "filter" || mode == "stageb")) ||
        (argc == 5 && mode == "read") || (argc == 4 && mode == "record") ||
        (argc == 5 && mode == "asset" &&
         (std::string(argv[2]) == "r" || std::string(argv[2]) == "a"))))
  {
    std::cerr
        << "usage: palace-idv2-bridge filter <family .npz or directory> <out dir>\n"
           "       palace-idv2-bridge asset r|a <asset .npz or directory> <out dir>\n"
           "       palace-idv2-bridge stageb <stage-A asset .npz or directory> <out dir>\n"
           "       palace-idv2-bridge read <stage-A asset> <points .npz or directory> <out "
           "dir>\n"
           "       palace-idv2-bridge record <stage-A asset> <points .npz or directory>\n";
    return 2;
  }
  try
  {
    if (mode == "record")
    {
      // the guard's tally of stage B and read() per call string, to stdout
      std::size_t chains = 0;
      SiteTally tally;
      ReadOfAsset(argv[2], argv[3], chains, &tally);
      std::cout << "# bridge record: " << argv[2] << ": " << chains << " chains\n";
      for (const auto &[site, r] : tally.rows)
      {
        std::cout << site << "\t" << r.calls << "\t" << r.values << "\t" << r.inside << "\t"
                  << r.flipped << "\t" << std::setprecision(17) << r.min_q << "\t"
                  << r.max_raise << "\t" << r.raised << "\n";
      }
      return 0;
    }
    if (mode == "read")
    {
      std::size_t chains = 0;
      identv2::io::WriteColumns(argv[4], ReadOfAsset(argv[2], argv[3], chains));
      std::cout << "bridge read: " << argv[2] << ": " << chains << " chains -> " << argv[4]
                << "\n";
      return 0;
    }
    if (mode == "stageb")
    {
      std::size_t chains = 0;
      identv2::io::WriteColumns(argv[3], StageBOfAsset(argv[2], chains));
      std::cout << "bridge stageb: " << argv[2] << ": " << chains << " chains -> "
                << argv[3] << "\n";
      return 0;
    }
    if (mode == "asset")
    {
      std::size_t chains = 0;
      identv2::io::WriteColumns(argv[4], AssetRoundTrip(argv[2][0], argv[3], chains));
      std::cout << "bridge asset: " << argv[3] << ": " << chains << " chains -> " << argv[4]
                << "\n";
      return 0;
    }
    std::size_t chains = 0;
    const auto out = FilterFamily(identv2::io::ReadColumns(argv[2]), chains);
    identv2::io::WriteColumns(argv[3], out);
    std::cout << "bridge filter: " << argv[2] << ": " << chains << " chains -> " << argv[3]
              << "\n";
  }
  catch (const std::exception &e)
  {
    std::cerr << "bridge filter: " << e.what() << "\n";
    return 1;
  }
  return 0;
}
