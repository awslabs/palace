// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <random>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2problems.hpp"

// Package S-A's kernels of the exact pair predicate (identificationv2problems.cpp): the
// expansions kept in place and the exact-value flag after a failed filter. This unit is
// compiled without contraction, as the predicates' unit is (test/unit/CMakeLists.txt).

namespace palace::identv2
{

namespace
{

// TODAY'S FORM: the predicates' expansion arithmetic as main 0f66710e94 has it (one heap
// vector an operation), verbatim but for the names. The in-place form must equal it term
// for term.
using HeapExpansion = std::vector<double>;

void TodayTwoSum(double a, double b, double &x, double &y)
{
  x = a + b;
  const double bv = x - a, av = x - bv;
  y = (a - av) + (b - bv);
}

void TodaySplit(double a, double &hi, double &lo)
{
  const double c = 134217729.0 * a;  // 2^27 + 1
  hi = c - (c - a);
  lo = a - hi;
}

void TodayTwoProduct(double a, double b, double &x, double &y)
{
  x = a * b;
  double ah, al, bh, bl;
  TodaySplit(a, ah, al);
  TodaySplit(b, bh, bl);
  y = al * bl - (((x - ah * bh) - al * bh) - ah * bl);
}

HeapExpansion TodayAdd(const HeapExpansion &e, const HeapExpansion &f)
{
  HeapExpansion h = e;
  for (const double b : f)
  {
    HeapExpansion g;
    double q = b;
    for (const double ei : h)
    {
      double s, r;
      TodayTwoSum(q, ei, s, r);
      q = s;
      if (r != 0.0)
      {
        g.push_back(r);
      }
    }
    if (q != 0.0)
    {
      g.push_back(q);
    }
    h = std::move(g);
  }
  return h;
}

HeapExpansion TodayScale(const HeapExpansion &e, double b)
{
  HeapExpansion h;
  if (e.empty() || b == 0.0)
  {
    return h;
  }
  double q, hh;
  TodayTwoProduct(e[0], b, q, hh);
  if (hh != 0.0)
  {
    h.push_back(hh);
  }
  for (std::size_t i = 1; i < e.size(); i++)
  {
    double p1, p0, s, r;
    TodayTwoProduct(e[i], b, p1, p0);
    TodayTwoSum(q, p0, s, r);
    if (r != 0.0)
    {
      h.push_back(r);
    }
    TodayTwoSum(p1, s, q, r);
    if (r != 0.0)
    {
      h.push_back(r);
    }
  }
  if (q != 0.0)
  {
    h.push_back(q);
  }
  return h;
}

HeapExpansion TodayMul(const HeapExpansion &e, const HeapExpansion &f)
{
  HeapExpansion h;
  for (const double b : f)
  {
    h = TodayAdd(h, TodayScale(e, b));
  }
  return h;
}

HeapExpansion TodayNeg(HeapExpansion e)
{
  for (double &x : e)
  {
    x = -x;
  }
  return e;
}

bool SameTerms(const std::vector<double> &a, const std::vector<double> &b)
{
  if (a.size() != b.size())
  {
    return false;
  }
  for (std::size_t i = 0; i < a.size(); i++)
  {
    if (std::bit_cast<std::uint64_t>(a[i]) != std::bit_cast<std::uint64_t>(b[i]))
    {
      return false;
    }
  }
  return true;
}

// A seeded binary64 of either sign with a binary exponent in [lo, hi] and a mantissa of
// 53 bits, or of 1 to 4 bits (short mantissas make exact products and long sparse sums).
double Draw(std::mt19937_64 &g, int lo, int hi)
{
  const int x = std::uniform_int_distribution<int>(lo, hi)(g);
  const bool full = g() % 2 == 0;
  const double m = full ? 1.0 + std::ldexp(static_cast<double>(g() >> 12), -52)
                        : static_cast<double>(1 + 2 * (g() % 8)) / 8.0;
  return std::ldexp(g() % 2 == 0 ? m : -m, x);
}

// Every term's binary exponent within [-300, 300]: products of two such stay far from
// overflow and underflow (the domain the arithmetic is error-free on).
bool InRange(const HeapExpansion &e)
{
  for (const double t : e)
  {
    if (std::ilogb(t) < -300 || std::ilogb(t) > 300)
    {
      return false;
    }
  }
  return true;
}

}  // namespace

TEST_CASE("IdentificationV2 expansions: the in-place terms equal today's heap form on a "
          "million seeded operations",
          "[identificationv2][Serial]")
{
  // A pool of expansions, kept: 128 sparse ones (one bit a term, every second bit; 1 to 100
  // terms at binary exponents -290 .. -71, or 1 to 80 at 100 .. 279: a low one and a high
  // one add into the union of their terms) and 64 sums of 1 to 4 drawn doubles; replaced by
  // results of their kind: 128 short ones (at most 8 terms) and 192 others (first sums of 1
  // to 6 drawn doubles and products of two such). Then a million drawn operations by the
  // kernel and by today's form, every term's bits compared.
  std::mt19937_64 g(20261204);
  const std::size_t cap = ExpansionInlineTerms();
  std::vector<HeapExpansion> pool;
  for (int k = 0; k < 128; k++)
  {
    HeapExpansion e;
    const bool low = k % 2 == 0;
    const int n = 1 + static_cast<int>(g() % (low ? 100 : 80)),
              x0 = (low ? -290 : 100) + static_cast<int>(g() % 20);
    for (int i = 0; i < n; i++)
    {
      e.push_back(std::ldexp(g() % 2 == 0 ? 1.0 : -1.0, x0 + 2 * i));
    }
    pool.push_back(e);
  }
  const auto dense = [&](int most)
  {
    HeapExpansion e;
    for (int i = 1 + static_cast<int>(g() % most); i > 0; i--)
    {
      e = TodayAdd(e, {Draw(g, -40, 40)});
    }
    return e;
  };
  for (int k = 0; k < 384; k++)
  {
    const HeapExpansion a = dense(k < 64 ? 4 : 6);
    pool.push_back(k < 192 ? a : TodayMul(a, dense(6)));
  }
  const auto pick = [&](std::size_t most) -> const HeapExpansion &
  {
    while (true)
    {
      const auto &e = pool[g() % pool.size()];
      if (e.size() <= most)
      {
        return e;
      }
    }
  };
  std::size_t equal = 0, on_heap = 0, crossed = 0, held_inline = 0, longest = 0;
  constexpr std::size_t kOperations = 1000000;
  for (std::size_t n = 0; n < kOperations; n++)
  {
    const auto op = static_cast<ExpansionOp>(g() % 5);
    HeapExpansion e = pick(op == ExpansionOp::kProduct ? 40 : 1000), f, want;
    switch (op)
    {
      case ExpansionOp::kSum:
      case ExpansionOp::kDifference:
        if (g() % 4 == 0)  // a low sparse one and a high one
        {
          const std::size_t k = 2 * (g() % 64);
          e = pool[k];
          f = pool[k + 1];
        }
        else
        {
          f = pick(g() % 4 == 0 ? 1000 : 8);
        }
        want = op == ExpansionOp::kSum ? TodayAdd(e, f) : TodayAdd(e, TodayNeg(f));
        break;
      case ExpansionOp::kScale:
        f = {Draw(g, -40, 40)};
        want = TodayScale(e, f[0]);
        break;
      case ExpansionOp::kProduct:
        f = pick(4);
        want = TodayMul(e, f);
        break;
      case ExpansionOp::kNegation:
        want = TodayNeg(e);
        break;
    }
    const auto got = ExpansionKernel(op, e, f);
    equal += SameTerms(got.terms, want);
    on_heap += got.on_heap;
    held_inline += !got.on_heap;
    crossed += got.on_heap && e.size() <= cap && f.size() <= cap;
    longest = std::max(longest, want.size());
    if (!want.empty() && want.size() <= 160 && InRange(want))
    {
      pool[want.size() <= 8 ? 192 + g() % 128 : 320 + g() % 192] = want;
    }
  }
  CHECK(equal == kOperations);
  CHECK(held_inline >= kOperations / 4);
  CHECK(on_heap >= 10000);
  CHECK(crossed >= 1000);
  CHECK(longest > cap);
  CHECK(cap == 64);
}

}  // namespace palace::identv2
