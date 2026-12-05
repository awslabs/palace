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

TEST_CASE(
    "IdentificationV2 expansions: the exact-value flag fires only on an exact plain value",
    "[identificationv2][Serial]")
{
  // MUST FIRE: exact products, sums and differences, exact cancellations, an exact zero
  // factor times an inexact value.
  const double u = 1.0 + 0x1p-52;  // one unit in the last place above 1
  auto f = FlaggedDotMinusTimes(3.0, 5.0, -5.0, 3.0, 0.0, 1.0);
  CHECK((f.exact && f.value == 0.0 &&
         ExactDotMinusTimesSign(3.0, 5.0, -5.0, 3.0, 0.0, 1.0) == 0));
  f = FlaggedDotMinusTimes(3.0, 5.0, 0.0, 7.0, 15.0, 2.0);
  CHECK((f.exact && f.value == 0.0 &&
         ExactDotMinusTimesSign(3.0, 5.0, 0.0, 7.0, 15.0, 2.0) == 0));
  f = FlaggedDotMinusTimes(3.0, 0.25, 1.5, 2.0, 0.5, -0.5);
  CHECK((f.exact && f.value == -1.625));
  f = FlaggedDotMinusTimes(u, u, 1.0, 1.0, 0.0, 0.0);
  CHECK(
      (f.exact && f.value == 0.0 && ExactDotMinusTimesSign(u, u, 1.0, 1.0, 0.0, 0.0) == 0));
  // MUST NOT FIRE: u u is inexact by one unit in the last place (1 + 2^-51 + 2^-104 rounds
  // to 1 + 2^-51): the plain value is 0, the exact value 2^-104 (by a sum and by a
  // difference; an inexact 0 times an exact 1 is not an exact zero factor); a sum
  // 1 + 2^-53 and a difference 1 - 2^-54 that round to 1.
  f = FlaggedDotMinusTimes(u, u, -(1.0 + 0x1p-51), 1.0, 0.0, 1.0);
  CHECK((!f.exact && f.value == 0.0));
  CHECK(ExactDotMinusTimesSign(u, u, -(1.0 + 0x1p-51), 1.0, 0.0, 1.0) == 1);
  f = FlaggedDotMinusTimes(u, u, 0.0, 0.0, 1.0 + 0x1p-51, 1.0);
  CHECK((!f.exact && f.value == 0.0));
  CHECK(ExactDotMinusTimesSign(u, u, 0.0, 0.0, 1.0 + 0x1p-51, 1.0) == 1);
  f = FlaggedDotMinusTimes(1.0, 1.0, 0x1p-53, 1.0, 0.0, 1.0);
  CHECK((!f.exact && f.value == 1.0));
  f = FlaggedDotMinusTimes(1.0, 1.0, 0.0, 0.0, 0x1p-54, 1.0);
  CHECK((!f.exact && f.value == 1.0 &&
         ExactDotMinusTimesSign(1.0, 1.0, 0.0, 0.0, 0x1p-54, 1.0) == 1));
  // THE INEXACT VALUE SECOND (MINORS-OWED 74): z (u u - (1 + 2^-51)) with an exact z = 1
  // times the inexact 0 is not flagged (a flag that reads the first operand only fires
  // here), its sign +1; an exact zero factor first is the exact 0.
  f = FlaggedTimesDotMinus(1.0, u, u, -(1.0 + 0x1p-51), 1.0, 0.0);
  CHECK((!f.exact && f.value == 0.0));
  CHECK(ExactTimesDotMinusSign(1.0, u, u, -(1.0 + 0x1p-51), 1.0, 0.0) == 1);
  f = FlaggedTimesDotMinus(0.0, u, u, -(1.0 + 0x1p-51), 1.0, 0.0);
  CHECK((f.exact && f.value == 0.0 &&
         ExactTimesDotMinusSign(0.0, u, u, -(1.0 + 0x1p-51), 1.0, 0.0) == 0));

  // A SEEDED BATTERY of a million draws (short mantissas, exact and near cancellations,
  // zero factors): a flagged value is the exact value (today's expansion of the same
  // polynomial: no term and the value 0, or one term equal to it); the sign decided equals
  // that expansion's sign on every draw.
  std::mt19937_64 g(20261205);
  const auto one = [](double x) { return x == 0.0 ? HeapExpansion{} : HeapExpansion{x}; };
  std::size_t fired = 0, not_fired = 0, false_exact = 0, sign_equal = 0;
  constexpr std::size_t kDraws = 1000000;
  for (std::size_t n = 0; n < kDraws; n++)
  {
    const double x0 = Draw(g, -20, 20), y0 = Draw(g, -20, 20);
    double x1 = Draw(g, -20, 20), y1 = Draw(g, -20, 20), w = 0.0, z = Draw(g, -20, 20);
    switch (g() % 5)
    {
      case 0:  // an exact cancellation
        x1 = -y0;
        y1 = x0;
        break;
      case 1:  // the plain product cancelled by the sum: the rest is its rounding error
        x1 = -(x0 * y0);
        y1 = 1.0;
        break;
      case 2:  // the same by the difference
        x1 = 0.0;
        w = x0 * y0;
        break;
      case 3:  // the plain product less one unit in the last place
        x1 = 0.0;
        w = std::nextafter(x0 * y0, 0.0);
        break;
      default:
        w = Draw(g, -20, 20);
        break;
    }
    z = g() % 8 == 0 ? 0.0 : z;
    const auto want =
        TodayMul(TodayAdd(TodayAdd(TodayMul(one(x0), one(y0)), TodayMul(one(x1), one(y1))),
                          TodayNeg(one(w))),
                 one(z));
    const int sign = want.empty() ? 0 : (want.back() > 0.0 ? 1 : -1);
    const auto p = FlaggedDotMinusTimes(x0, y0, x1, y1, w, z);
    fired += p.exact;
    not_fired += !p.exact;
    false_exact += p.exact && !((want.empty() && p.value == 0.0) ||
                                (want.size() == 1 && want[0] == p.value));
    sign_equal += ExactDotMinusTimesSign(x0, y0, x1, y1, w, z) == sign;
  }
  CHECK(false_exact == 0);
  CHECK(sign_equal == kDraws);
  CHECK(fired >= kDraws / 10);
  CHECK(not_fired >= kDraws / 10);
}

}  // namespace palace::identv2
