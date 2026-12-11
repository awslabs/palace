// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0
// The bucket index of SectionCandidates against the plain scan of its bucket (WR-R25 (B)),
// on random and adversarial sections; FindStation's answer under a reversed library order;
// the bound of mode (ii). Written by the package's fresh review; it kills the window
// narrowed by m and the bound a - t, which the lookup's own index case does not.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <string>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "models/identificationv2library.hpp"
#include "models/identificationv2lookup.hpp"
#include "models/identificationv2problems.hpp"
using namespace palace;
using namespace palace::identv2;
using json = nlohmann::json;
namespace
{
std::mt19937_64 gen(20261209);
double U(double lo, double hi)
{
  return std::uniform_real_distribution<double>(lo, hi)(gen);
}
double Pm(double x)
{
  return std::round(x * 1e6) / 1e6;
}
const double kA = 30.0, kT = kMatchingToleranceR * 10.0;  // a; t R as the index forms it
struct Iv
{
  double x0, x1;
  std::uint8_t kind;
  std::int32_t group;
};
SectionProblem Make(const std::vector<Iv> &s0, bool facing, const std::vector<Iv> &s1)
{
  SectionProblem s;
  s.disc = facing ? "[\"scan facing\"]" : "[\"scan plain\"]";
  s.R = 10.0, s.a = kA, s.own_group = 0, s.facing = facing, s.g = facing ? 6.0 : NAN;
  for (int j = 0; j < 2; j++)
  {
    for (const Iv &v : (j == 0 ? s0 : s1))
    {
      s.x0[j].push_back(v.x0), s.x1[j].push_back(v.x1);
      s.kind[j].push_back(v.kind), s.group[j].push_back(v.group);
    }
  }
  return s;
}
std::uint8_t Kind()
{
  return U(0, 1) < 0.5 ? kKindGround : kKindOther;
}
// A drawn section on the 1-pm grid: neighbours on x < 0 (one or two), the own strip [0, w]
// (w = a: clipped), one beyond it; a facing sheet (g = 6) with one interval to a side.
SectionProblem Draw()
{
  const bool facing = U(0, 1) < 0.3;
  const double w = U(0, 1) < 0.2 ? kA : Pm(U(0.5, 25.0));
  std::vector<Iv> s0, s1;
  if (U(0, 1) < 0.8)
  {
    const double e = -Pm(U(0.3, 20.0)), b = U(0, 1) < 0.5 ? -kA : Pm(U(-kA + 1.0, e - 0.3));
    if (b > -kA && U(0, 1) < 0.5)
      s0.push_back({-kA, Pm(b - U(0.1, 0.9)), Kind(), 3});
    s0.push_back({b, e, Kind(), 1});
  }
  s0.push_back({0.0, w, kKindOwn, 0});
  if (w < kA - 1.0 && U(0, 1) < 0.5)
  {
    const double c = Pm(w + U(0.3, kA - w - 0.5));
    s0.push_back({c, U(0, 1) < 0.5 ? kA : Pm(U(c + 0.1, kA)), Kind(), 2});
  }
  if (facing)
  {
    const double p = Pm(U(-25.0, 25.0));
    s1.push_back(U(0, 1) < 0.5 ? Iv{-kA, p, Kind(), 4}
                               : Iv{p, U(0, 1) < 0.5 ? kA : Pm(U(p + 0.5, kA)), Kind(), 4});
  }
  return Make(s0, facing, s1);
}
// An end moved: by 0, by a draw within 1.2 t, or by exactly t (in double) and k ulps, k in
// -2..2: the exact clause's edge on either side.
double Move(double x)
{
  const double u = U(0, 1), sg = U(0, 1) < 0.5 ? -1.0 : 1.0;
  if (u < 0.3)
    return x;
  if (u < 0.65)
    return x + sg * U(0.0, 1.2 * kT);
  double y = x + sg * kT;
  for (int k = static_cast<int>(std::floor(U(-2.0, 3.0))); k != 0; k -= (k > 0) ? 1 : -1)
    y = std::nextafter(y, k > 0 ? 1e9 : -1e9);
  return y;
}
// A station near representative p: every end inside (-a, a) moved but the served edge's.
SectionProblem Near(const SectionProblem &p)
{
  for (int attempt = 0; attempt < 20; attempt++)
  {
    auto s = p;
    for (std::size_t j = 0; j < 2; j++)
      for (std::size_t i = 0; i < s.x0[j].size(); i++)
      {
        if (s.x0[j][i] > -kA && !(j == 0 && s.x0[j][i] == 0.0))
          s.x0[j][i] = Move(s.x0[j][i]);
        if (s.x1[j][i] < kA)
          s.x1[j][i] = Move(s.x1[j][i]);
      }
    if (CheckSectionProblem(s).empty())
      return s;
  }
  return p;
}
LibraryEntry Entry(const std::string &name, std::int64_t rank, const SectionProblem &s)
{
  LibraryEntry e;  // as EntrySection of test-identificationv2lookup.cpp
  e.build.row = {"SECTION", "key-" + name, "", name, "", "BUILT", true, rank};
  e.build.entry = json::object({{"smp", json::object()},
                                {"substrate_side", 1},
                                {"flags", json::array()},
                                {"box_of", nullptr},
                                {"not_built", json(nullptr)}});
  e.record.K = static_cast<std::uint8_t>(kModeCount);
  e.section = s;
  return e;
}
double Ulps(double x, int k)
{
  for (; k != 0; k -= (k > 0) ? 1 : -1)
    x = std::nextafter(x, k > 0 ? 1e9 : -1e9);
  return x;
}
std::vector<std::string> Sorted(std::vector<std::string> v)
{
  std::sort(v.begin(), v.end());
  return v;
}
}  // namespace

TEST_CASE(
    "IdentificationV2 lookup: SectionCandidates holds every answer of the plain scan of "
    "its bucket; the library's order decides nothing",
    "[identificationv2][lookup][Serial]")
{
  std::vector<SectionProblem> reps, stations;
  for (int i = 0; i < 4000; i++)
    reps.push_back(Draw());
  for (int i = 0; i < 300; i++)  // many equal sections (ties of every number)
    reps.push_back(reps[7]);
  for (std::size_t i = 0; i < 40; i++)  // refused for their own input (R < 0)
    reps.push_back(reps[i]), reps.back().R = -1.0;
  const std::vector<double> d_um = {-1e-12, -4e-15, 4e-15, 1e-12};
  for (int k = -3; k <= 3; k++)  // mode (ii)'s band: an end at depth near |x| = a - 2 t
    reps.push_back(
        Make({{-kA, Ulps(-(kA - 2.0 * kT), k), kKindGround, 1}, {0.0, kA, kKindOwn, 0}},
             false, {}));
  for (const double d : d_um)
    reps.push_back(Make(
        {{-kA, -(kA - 2.0 * kT) + d, kKindGround, 1}, {0.0, kA, kKindOwn, 0}}, false, {}));
  const std::size_t n_drawn = 4000, n_reps = reps.size();
  for (int k = 0; k < 5000; k++)  // random: near a drawn representative, or drawn afresh
    stations.push_back(k % 10 == 9 ? Draw() : Near(reps[gen() % n_drawn]));
  const std::size_t n_random = stations.size();
  for (int k = -3; k <= 3; k++)  // a shallow end near |x| = a - t: mode (ii) or one pick
    stations.push_back(Make(
        {{-kA, Ulps(-(kA - kT), k), kKindGround, 1}, {0.0, kA, kKindOwn, 0}}, false, {}));
  for (const double d : d_um)
    stations.push_back(
        Make({{-kA, -(kA - kT) + d, kKindGround, 1}, {0.0, kA, kKindOwn, 0}}, false, {}));
  for (int k = 0; k < 10; k++)  // near the 300 equal sections
    stations.push_back(Near(reps[7]));
  for (std::size_t r = 0; r < 40; r++)  // one end of a representative moved by t, +- k ulps
    for (int k = -3; k <= 3; k++)
    {
      auto s = reps[100 + r];
      std::size_t i = 0;
      while (s.x0[0][i] != 0.0)
        i++;
      double &x = (s.x1[0][i] < kA || i == 0) ? s.x1[0][i] : s.x1[0][i - 1];
      x = Ulps(x + ((r % 2) ? kT : -kT), k);
      if (CheckSectionProblem(s).empty())
        stations.push_back(s);
    }
  Library library;
  for (std::size_t i = 0; i < n_reps; i++)
    library.entries.push_back(Entry("r" + std::to_string(i), std::int64_t(i) + 1, reps[i]));
  const auto no_contacts = [](const LibraryEntry &) { return SheetContacts{}; };
  LibraryLookup lookup(library, {}, no_contacts);
  std::vector<std::string> keys;
  for (const auto &p : reps)
    keys.push_back(BucketKey2D(p));
  std::int64_t tested = 0, within = 0, needed = 0, missed = 0, adv_in = 0, adv_ends = 0;
  for (std::size_t k = 0; k < stations.size(); k++)
  {
    const auto &st = stations[k];
    REQUIRE(CheckSectionProblem(st).empty());
    const auto cand = lookup.SectionCandidates(st);
    const auto key = BucketKey2D(st);
    tested += static_cast<std::int64_t>(cand.size());
    for (std::size_t i = 0; i < n_reps; i++)
    {
      if (keys[i] != key)
        continue;
      const auto d = Within2D(st, reps[i], kMatchingToleranceR);
      const bool need = d.within || d.cause == static_cast<std::uint8_t>(Cause2D::kInput);
      within += d.within ? 1 : 0, needed += need ? 1 : 0;
      if (k >= n_random)  // the adversarial stations: near ties fall both ways
      {
        adv_in += d.within ? 1 : 0;
        adv_ends += (d.cause == static_cast<std::uint8_t>(Cause2D::kOwnEnds)) ? 1 : 0;
      }
      if (need && !std::binary_search(cand.begin(), cand.end(), i))
      {
        missed++;
        if (missed <= 5)
          WARN("MISSED: station " << k << " representative " << i);
      }
    }
  }
  WARN("lookup index: stations " << stations.size() << " (random " << n_random << "), reps "
                                 << n_reps << "; tested " << tested << ", needed " << needed
                                 << ", within " << within << "; adversarial within "
                                 << adv_in << ", end refusals " << adv_ends << "; missed "
                                 << missed);
  CHECK(missed == 0);
  CHECK(within > 1000);
  CHECK(adv_in > 0);
  CHECK(adv_ends > 0);
  // The order of testing decides nothing: the library reversed (the same ranks), the answer
  // of FindStation by name.
  Library reversed;
  for (std::size_t i = n_reps; i-- > 0;)
    reversed.entries.push_back(library.entries[i]);
  LibraryLookup lookup_r(reversed, {}, no_contacts);
  const auto name = [](const Library &l, std::int64_t e)
  { return l.entries[static_cast<std::size_t>(e)].build.row.name; };
  std::int64_t compared = 0, served = 0, differ = 0;
  for (std::size_t k = 0; k < stations.size(); k += 3)
  {
    LookupStation ls{
        static_cast<std::int64_t>(k), stations[k], -1, "s", 1000, json::object()};
    const auto a = lookup.FindStation(ls, nullptr), b = lookup_r.FindStation(ls, nullptr);
    std::vector<std::string> ca, cb, ra, rb;
    for (const auto &c : a.candidates)
      ca.push_back(name(library, static_cast<std::int64_t>(c.entry)));
    for (const auto &c : b.candidates)
      cb.push_back(name(reversed, static_cast<std::int64_t>(c.entry)));
    for (const auto &r : a.refused)
      ra.push_back(name(library, r[0]));
    for (const auto &r : b.refused)
      rb.push_back(name(reversed, r[0]));
    const bool same = a.reason == b.reason && a.cause == b.cause && ca == cb &&
                      Sorted(ra) == Sorted(rb) && a.refused_pairs == b.refused_pairs &&
                      a.refused_serving == b.refused_serving && a.fallback == b.fallback;
    differ += same ? 0 : 1;
    compared++, served += a.candidates.empty() ? 0 : 1;
  }
  WARN("lookup order: " << compared << " stations compared, " << served
                        << " with candidates, " << differ << " differ");
  CHECK(differ == 0);
  CHECK(served > 100);
}

TEST_CASE("IdentificationV2 lookup: mode (ii) needs the bound a - 2t, an own end between "
          "a - 2t and a - t",
          "[identificationv2][lookup][Serial]")
{
  // Representative: the own strip to w = a - 1.5 t (at depth), nothing else; station: the
  // own strip to a - 0.6 t (shallow: no end at depth). Within2D holds (the ends 0.9 t
  // apart).
  Library library;
  const auto rep = Make({{0.0, kA - 1.5 * kT, kKindOwn, 0}}, false, {});
  const auto st = Make({{0.0, kA - 0.6 * kT, kKindOwn, 0}}, false, {});
  library.entries.push_back(Entry("w", 1, rep));
  LibraryLookup lookup(library, {}, [](const LibraryEntry &) { return SheetContacts{}; });
  REQUIRE(Within2D(st, rep, kMatchingToleranceR).within);
  CHECK(lookup.SectionCandidates(st) == std::vector<std::size_t>{0});
}
