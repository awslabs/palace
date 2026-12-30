// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, the packed forms of the root's spread (identificationv2spread.hpp):
// the packers take arithmetic and enum values, std::array of them and std::pair of them,
// and refuse a pointer, a view, a string or a struct when compiled; a pair, a nested array
// and a chain reading's concentration cores go and come back to the bit.

#include <array>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2readingpack.hpp"
#include "models/identificationv2sections.hpp"
#include "models/identificationv2spread.hpp"
#include "models/identificationv2statement.hpp"

using namespace palace::identv2;

namespace
{

enum class HandKind : std::int16_t
{
  kA = 3,
  kB = -7
};

struct HandValue
{
  double x = 0.0;
};

template <class T>
constexpr bool kWriterTakes = requires(SpreadWriter w, const T &v) { w.Put(v); };
template <class T>
constexpr bool kVectorTakes =
    requires(SpreadWriter w, const std::vector<T> &v) { w.PutVector(v); };
template <class T>
constexpr bool kReaderTakes = requires(SpreadReader r) { r.template Get<T>(); };

static_assert(kWriterTakes<double> && kWriterTakes<bool> && kWriterTakes<HandKind>);
static_assert(kWriterTakes<std::array<std::array<double, 3>, 3>>);
static_assert(kWriterTakes<std::pair<std::int32_t, double>>);
static_assert(kVectorTakes<std::pair<std::uint8_t, std::array<double, 2>>>);
static_assert(kReaderTakes<std::pair<std::int32_t, double>> && kReaderTakes<HandKind>);
// A pointer or a view carries an address, a string or a struct its own layout: refused.
static_assert(!kWriterTakes<const double *> && !kWriterTakes<std::string_view>);
static_assert(!kWriterTakes<std::string> && !kWriterTakes<HandValue>);
static_assert(!kWriterTakes<S2Params> && !kWriterTakes<Core>);
static_assert(!kWriterTakes<std::pair<const double *, int>>);
static_assert(!kWriterTakes<std::array<std::string_view, 2>>);
static_assert(!kVectorTakes<const char *> && !kVectorTakes<Core>);
static_assert(!kReaderTakes<std::string_view> && !kReaderTakes<double *>);

bool SameBits(double a, double b)
{
  return std::memcmp(&a, &b, sizeof(double)) == 0;
}

}  // namespace

TEST_CASE("IdentificationV2 spread: a pair and a nested array go and come back to the bit",
          "[identificationv2][Serial]")
{
  const std::vector<std::pair<std::int32_t, double>> pairs = {
      {-3, 0.1}, {7, -2.5e-300}, {0, 1.0 / 3.0}};
  const std::array<std::array<double, 2>, 2> nested = {{{1.5, -0.0}, {6.02e23, 4.9e-324}}};
  SpreadWriter w;
  w.PutVector(pairs), w.Put(nested), w.Put(HandKind::kB), w.Put(pairs[2]);
  // A pair goes as its two members, without the padding byte between them in memory.
  CHECK(w.out.size() == 8 + 3 * (4 + 8) + 4 * 8 + 2 + (4 + 8));
  SpreadReader r{w.out};
  const auto pairs_back = r.Vector<std::pair<std::int32_t, double>>();
  const auto nested_back = r.Get<std::array<std::array<double, 2>, 2>>();
  CHECK(r.Get<HandKind>() == HandKind::kB);
  const auto last = r.Get<std::pair<std::int32_t, double>>();
  CHECK(r.at == w.out.size());
  REQUIRE(pairs_back.size() == pairs.size());
  for (std::size_t i = 0; i < pairs.size(); i++)
  {
    CHECK(pairs_back[i].first == pairs[i].first);
    CHECK(SameBits(pairs_back[i].second, pairs[i].second));
  }
  for (std::size_t i = 0; i < 2; i++)
  {
    for (std::size_t j = 0; j < 2; j++)
    {
      CHECK(SameBits(nested_back[i][j], nested[i][j]));
    }
  }
  CHECK((last.first == 0 && SameBits(last.second, 1.0 / 3.0)));
  // A count beyond the block's bytes is a truncated block, not an allocation of it.
  SpreadWriter bad;
  bad.Put<std::uint64_t>(1000), bad.Put<std::int32_t>(1);
  SpreadReader rb{bad.out};
  CHECK_THROWS_AS((rb.Vector<std::pair<std::int32_t, double>>()), std::runtime_error);
}

TEST_CASE("IdentificationV2 spread: a reading's concentration cores go member by member "
          "and come back to the bit",
          "[identificationv2][Serial]")
{
  ChainReading reading;
  ConcRun run;
  run.cores = {Core{0.25, 1.75, 31.5}, Core{-0.0, 2.0e-17, 1.0 / 7.0}};
  run.full = true, run.i0 = 4, run.i1 = 2;
  run.gaps_c = {12.5}, run.F_cores = {0.5, 0.75}, run.F_gaps = {0.0};
  reading.atoms.runs = {run, ConcRun{}};
  SpreadWriter out;
  PackChainReading(out, reading);
  SpreadReader in{out.out};
  const ChainReading back = UnpackChainReading(in);
  CHECK(in.at == out.out.size());
  REQUIRE(back.atoms.runs.size() == 2);
  const std::vector<Core> &cores = back.atoms.runs[0].cores;
  REQUIRE(cores.size() == 2);
  for (std::size_t k = 0; k < 2; k++)
  {
    CHECK(SameBits(cores[k].a, run.cores[k].a));
    CHECK(SameBits(cores[k].b, run.cores[k].b));
    CHECK(SameBits(cores[k].cmax, run.cores[k].cmax));
  }
  CHECK(back.atoms.runs[0].full);
  CHECK((back.atoms.runs[0].i0 == 4 && back.atoms.runs[0].i1 == 2));
  CHECK(back.atoms.runs[1].cores.empty());
  SpreadWriter again;
  PackChainReading(again, back);
  CHECK(again.out == out.out);
}
