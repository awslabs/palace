// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2problems.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <optional>
#include <set>
#include <stdexcept>
#include <tuple>
#include <utility>

namespace palace::identv2
{

namespace
{

constexpr double kEps = 0x1p-53;  // the unit round-off of binary64

// EXACT EXPANSION ARITHMETIC (Dekker 1971; Shewchuk 1997): a value is a sum of binary64
// terms, nonoverlapping and increasing in magnitude, zeros eliminated. Every operation is
// error-free under round-to-nearest with no fused multiply-add (contraction is off in this
// unit) and no underflow or overflow (the input domain of the header). Used only where a
// filter cannot decide a sign and the plain value is not certified exact (ExactSign).
//
// THE TERMS IN PLACE (package S-A): an expansion keeps up to kInlineTerms terms inside
// itself, and the next term moves all of them to the heap, where the arithmetic goes on: no
// length is ever cut. THE LENGTH BOUND (Shewchuk's rules for the routines below: a Lift has
// at most 1 term; e + f and e - f at most |e| + |f|; e x b at most 2 |e|; e x f at most
// 2 |e| |f|; -e |e|; every intermediate within its result's bound): a sign of degree <= 2
// in the differences (at most three products of two) has at most 24 terms and fits;
// SegmentWithin's degree-4 sign may reach 1,280 terms and the clause's degree-8 signs more
// than 10^4 (its domain caps a nonoverlapping expansion at 1,968), so those may pass the
// capacity and take the heap. The longest measured on the chips' cover pairs: 42 terms; the
// clause review's generated pairs reach 59 and a near-boundary SegmentWithin 71 (past 64:
// the heap, exact). 64 IS passed: the heap form is a path that runs, not a guard.
constexpr std::size_t kInlineTerms = 64;

// The terms: in in_ while heap_ is empty, else all of them in heap_ (heap_.size() == n_).
class Expansion
{
public:
  Expansion() = default;
  explicit Expansion(double x) : n_(1) { in_[0] = x; }
  Expansion(const Expansion &o) : n_(o.n_), heap_(o.heap_) { CopyInline(o); }
  Expansion(Expansion &&o) noexcept : n_(o.n_), heap_(std::move(o.heap_))
  {
    CopyInline(o);
    o.Clear();
  }
  // Never assigned (MINORS-OWED 73): a result is built in place or returned.
  Expansion &operator=(const Expansion &) = delete;
  Expansion &operator=(Expansion &&) = delete;

  std::size_t size() const { return n_; }
  bool empty() const { return n_ == 0; }
  bool OnHeap() const { return !heap_.empty(); }
  const double *begin() const { return heap_.empty() ? in_ : heap_.data(); }
  const double *end() const { return begin() + n_; }
  double *begin() { return heap_.empty() ? in_ : heap_.data(); }
  double *end() { return begin() + n_; }
  double back() const { return begin()[n_ - 1]; }
  double &operator[](std::size_t i) { return begin()[i]; }
  double operator[](std::size_t i) const { return begin()[i]; }

  // One more term; the (kInlineTerms + 1)-th moves every term to the heap.
  void push_back(double x)
  {
    if (heap_.empty() && n_ < kInlineTerms)
    {
      in_[n_++] = x;
      return;
    }
    if (heap_.empty())
    {
      heap_.assign(in_, in_ + n_);
    }
    heap_.push_back(x);
    n_++;
  }

  // Keeps the first k <= size() terms (the in-place grow's count of kept terms).
  void KeepFirst(std::size_t k)
  {
    if (!heap_.empty())
    {
      heap_.resize(k);
    }
    n_ = k;
  }

private:
  void CopyInline(const Expansion &o)
  {
    if (heap_.empty())
    {
      std::copy_n(o.in_, n_, in_);
    }
  }
  void Clear()
  {
    n_ = 0;
    heap_.clear();
  }

  std::size_t n_ = 0;
  double in_[kInlineTerms];
  std::vector<double> heap_;
};

inline void TwoSum(double a, double b, double &x, double &y)
{
  x = a + b;
  const double bv = x - a, av = x - bv;
  y = (a - av) + (b - bv);
}

inline void Split(double a, double &hi, double &lo)
{
  const double c = 134217729.0 * a;  // 2^27 + 1
  hi = c - (c - a);
  lo = a - hi;
}

inline void TwoProduct(double a, double b, double &x, double &y)
{
  x = a * b;
  double ah, al, bh, bl;
  Split(a, ah, al);
  Split(b, bh, bl);
  y = al * bl - (((x - ah * bh) - al * bh) - ah * bl);
}

// h + f in place, zeros eliminated: each term of f grown into h (Shewchuk's
// grow_expansion_zeroelim, repeated); the k-th kept term overwrites a term already read (f
// is never h itself).
void GrowInto(Expansion &h, const Expansion &f)
{
  for (const double b : f)
  {
    double q = b;
    std::size_t k = 0;
    for (std::size_t i = 0; i < h.size(); i++)
    {
      double s, r;
      TwoSum(q, h[i], s, r);
      q = s;
      if (r != 0.0)
      {
        h[k++] = r;
      }
    }
    h.KeepFirst(k);
    if (q != 0.0)
    {
      h.push_back(q);
    }
  }
}

// e + f (both expansions).
Expansion Add(const Expansion &e, const Expansion &f)
{
  Expansion h = e;
  GrowInto(h, f);
  return h;
}

// e x b (Shewchuk's scale_expansion_zeroelim).
Expansion Scale(const Expansion &e, double b)
{
  Expansion h;
  if (e.empty() || b == 0.0)
  {
    return h;
  }
  double q, hh;
  TwoProduct(e[0], b, q, hh);
  if (hh != 0.0)
  {
    h.push_back(hh);
  }
  for (std::size_t i = 1; i < e.size(); i++)
  {
    double p1, p0, s, r;
    TwoProduct(e[i], b, p1, p0);
    TwoSum(q, p0, s, r);
    if (r != 0.0)
    {
      h.push_back(r);
    }
    TwoSum(p1, s, q,
           r);  // p1 >= s in magnitude: the fast form would do; the plain one is exact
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

Expansion Mul(const Expansion &e, const Expansion &f)
{
  Expansion h;
  for (const double b : f)
  {
    GrowInto(h, Scale(e, b));
  }
  return h;
}

Expansion Neg(Expansion e)
{
  for (double &x : e)
  {
    x = -x;
  }
  return e;
}

// The sign of an expansion is its largest term's (zeros are eliminated).
int SignOf(const Expansion &e)
{
  return e.empty() ? 0 : (e.back() > 0.0 ? 1 : -1);
}

// THE FILTER'S NUMBER: a binary64 value with a bound on its distance to the exact value of
// the same polynomial in the inputs (a running error bound: each operation adds the inputs'
// bounds as they propagate and one unit round-off of its result; the bound's own rounding
// is covered by the factor 2 of Filtered's test).
struct Bounded
{
  double v = 0.0, e = 0.0;
};

inline Bounded operator+(Bounded a, Bounded b)
{
  const double v = a.v + b.v;
  return {v, a.e + b.e + kEps * std::abs(v)};
}
inline Bounded operator-(Bounded a, Bounded b)
{
  const double v = a.v - b.v;
  return {v, a.e + b.e + kEps * std::abs(v)};
}
inline Bounded operator*(Bounded a, Bounded b)
{
  const double v = a.v * b.v;
  return {v, std::abs(a.v) * b.e + std::abs(b.v) * a.e + a.e * b.e + kEps * std::abs(v)};
}

// THE EXACT NUMBER: an expansion with the same three operations.
struct Exact
{
  Expansion x;
};
inline Exact operator+(const Exact &a, const Exact &b)
{
  return {Add(a.x, b.x)};
}
inline Exact operator-(const Exact &a, const Exact &b)
{
  return {Add(a.x, Neg(b.x))};
}
inline Exact operator*(const Exact &a, const Exact &b)
{
  return {Mul(a.x, b.x)};
}

template <class T>
T Lift(double x);
template <>
inline Bounded Lift<Bounded>(double x)
{
  return {x, 0.0};
}
template <>
inline Exact Lift<Exact>(double x)
{
  return {x == 0.0 ? Expansion{} : Expansion{x}};
}

// THE PLAIN NUMBER AND ITS EXACT-VALUE FLAG (package S-A), for a sign the filter could not
// decide: the filter's own binary64 value (the same operations in the same order) and a
// flag that is true only if every operation was exact, so that the value IS the
// polynomial's exact value. A certified test: a Lift is exact; a sum or a difference of
// exact operands is exact when TwoSum's error term is 0 (s + r is the exact sum); a product
// is exact when an exact operand is 0 (the exact product is 0; 0 x a finite value is +-0),
// else when both operands are exact and TwoProduct's error term is 0 (error-free with no
// fused multiply-add and no underflow: the input domain; an overflow gives NaN, never 0).
struct Plain
{
  double v = 0.0;
  bool exact = false;
};
inline Plain operator+(Plain a, Plain b)
{
  double s, r;
  TwoSum(a.v, b.v, s, r);
  return {s, a.exact && b.exact && r == 0.0};
}
inline Plain operator-(Plain a, Plain b)
{
  double s, r;
  TwoSum(a.v, -b.v, s, r);
  return {s, a.exact && b.exact && r == 0.0};
}
inline Plain operator*(Plain a, Plain b)
{
  if ((a.exact && a.v == 0.0) || (b.exact && b.v == 0.0))
  {
    return {a.v * b.v, true};
  }
  double p, r;
  TwoProduct(a.v, b.v, p, r);
  return {p, a.exact && b.exact && r == 0.0};
}
template <>
inline Plain Lift<Plain>(double x)
{
  return {x, true};
}

// THE SIGN OF A POLYNOMIAL in binary64 inputs, decided exactly (5.3): poly is evaluated as
// a filter number; when its value lies within twice its bound of zero, as a plain number
// with its exact-value flag (the sign of an exact value is the exact sign); when that value
// is not exact, as an expansion.
template <class Poly>
int ExactSign(const Poly &poly)
{
  const Bounded f = poly.template operator()<Bounded>();
  if (f.v > 2.0 * f.e)
  {
    return 1;
  }
  if (f.v < -2.0 * f.e)
  {
    return -1;
  }
  const Plain p = poly.template operator()<Plain>();
  if (p.exact)
  {
    return (p.v > 0.0) - (p.v < 0.0);
  }
  return SignOf(poly.template operator()<Exact>().x);
}

// The sign of (b - a) . (d - c): THE DIRECTION CLAUSE (5.3) on unnormalised directions.
int DotSign(const double *a, const double *b, const double *c, const double *d)
{
  return ExactSign(
      [&]<class T>()
      {
        return (Lift<T>(b[0]) - Lift<T>(a[0])) * (Lift<T>(d[0]) - Lift<T>(c[0])) +
               (Lift<T>(b[1]) - Lift<T>(a[1])) * (Lift<T>(d[1]) - Lift<T>(c[1]));
      });
}

// |p - q|^2 <= (r1 - r2)^2, exactly (the end case of THE DISTANCE CLAUSE, 5.3).
bool PointWithin(const double *p, const double *q, double r1, double r2)
{
  return ExactSign(
             [&]<class T>()
             {
               const T dx = Lift<T>(p[0]) - Lift<T>(q[0]),
                       dy = Lift<T>(p[1]) - Lift<T>(q[1]);
               const T r = Lift<T>(r1) - Lift<T>(r2);
               return dx * dx + dy * dy - r * r;
             }) <= 0;
}

// THE DISTANCE CLAUSE (5.3): d(p, [a, b]) <= r1 - r2 (r1 >= r2), exactly: at an end
// |p - a|^2 <= r^2, in the interior |p - a|^2 |b - a|^2 - ((p - a) . (b - a))^2 <=
// r^2 |b - a|^2; the case itself by the exact signs of (p - a) . (b - a) and (p - b) .
// (b - a).
bool SegmentWithin(const double *p, const double *a, const double *b, double r1, double r2)
{
  if ((a[0] == b[0] && a[1] == b[1]) || DotSign(a, p, a, b) <= 0)
  {
    return PointWithin(p, a, r1, r2);
  }
  if (DotSign(b, p, a, b) >= 0)
  {
    return PointWithin(p, b, r1, r2);
  }
  return ExactSign(
             [&]<class T>()
             {
               const T wx = Lift<T>(p[0]) - Lift<T>(a[0]),
                       wy = Lift<T>(p[1]) - Lift<T>(a[1]);
               const T dx = Lift<T>(b[0]) - Lift<T>(a[0]),
                       dy = Lift<T>(b[1]) - Lift<T>(a[1]);
               const T r = Lift<T>(r1) - Lift<T>(r2), L2 = dx * dx + dy * dy,
                       s = wx * dx + wy * dy;
               return (wx * wx + wy * wy) * L2 - s * s - r * r * L2;
             }) <= 0;
}

// THE DEPTH CLAUSE (5.3): MODEL_CUT_R - d(p, S) >= t, i.e. some segment (or a polyline's
// one node) of the reading's stretch lies within MODEL_CUT_R - t of p, exactly.
bool DepthAtLeast(const double *p, const Reading3D &r, double cut_R, double t)
{
  if (!(cut_R >= t))
  {
    return false;
  }
  for (std::size_t j = 0; j + 1 < r.s_off.size(); j++)
  {
    const auto n0 = r.s_off[j], n1 = r.s_off[j + 1];
    if (n1 - n0 == 1 && PointWithin(p, &r.s[2 * n0], cut_R, t))
    {
      return true;
    }
    for (auto k = n0; k + 1 < n1; k++)
    {
      if (SegmentWithin(p, &r.s[2 * k], &r.s[2 * k + 2], cut_R, t))
      {
        return true;
      }
    }
  }
  return false;
}

// THE INPUT DOMAIN (the header): zero, or finite of magnitude in [2^-100, 2^100].
bool InDomain(double x)
{
  const double m = std::abs(x);
  return x == 0.0 || (m >= 0x1p-100 && m <= 0x1p100);
}

// GROUND IS A NAME (3.7): merged, a label 4 s + 2 reads 4 s + 3 and an occupancy 2 reads 3.
inline int RoleLabel(int l, GroundRole role)
{
  return (role == GroundRole::kMerged && l % 4 == kKindGround) ? l + 1 : l;
}
inline int RoleOccupancy(int o, GroundRole role)
{
  return (role == GroundRole::kMerged && o == kKindGround) ? kKindOther : o;
}

// |p1 - p0| > h, exactly (the subdivision's end: KEY_MIN_SPLIT, constants row 7).
bool LongerThan(const double *p0, const double *p1, double h)
{
  return ExactSign(
             [&]<class T>()
             {
               const T dx = Lift<T>(p1[0]) - Lift<T>(p0[0]),
                       dy = Lift<T>(p1[1]) - Lift<T>(p0[1]);
               return dx * dx + dy * dy - Lift<T>(h) * Lift<T>(h);
             }) > 0;
}

// The plain binary64 distance from p to the stretch (the prune's number only; 5.3).
double StretchDistance(const double *p, const Reading3D &r)
{
  double best = std::numeric_limits<double>::infinity();
  for (std::size_t j = 0; j + 1 < r.s_off.size(); j++)
  {
    for (auto k = r.s_off[j]; k < r.s_off[j + 1]; k++)
    {
      const double *a = &r.s[2 * k];
      const double *b = (k + 1 < r.s_off[j + 1]) ? &r.s[2 * k + 2] : a;
      const double dx = b[0] - a[0], dy = b[1] - a[1], L2 = dx * dx + dy * dy;
      const double u =
          L2 > 0.0 ? std::clamp(((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / L2, 0.0, 1.0)
                   : 0.0;
      best = std::min(best, std::hypot(p[0] - (a[0] + u * dx), p[1] - (a[1] + u * dy)));
    }
  }
  return best;
}

// K5's PRUNE (5.3, MINOR-5): a sub-piece is kept while 0.5 (d0 + d1 + L) >= t (the largest
// depth a 1-Lipschitz depth reaches on it). Not a polynomial: decided CONSERVATIVELY,
// dropped only when that bound plus a forward error of 2^-32 (1 + X + MODEL_CUT_R) (X the
// largest coordinate read; the binary64 error of these few operations is below 2^-47 of it)
// lies below t. Keeping decides nothing: a kept sub-piece refuses only through an end at
// depth >= t.
bool Pruned(const double *p0, const double *p1, const Reading3D &r, double smax,
            double cut_R, double t)
{
  const double d0 = cut_R - StretchDistance(p0, r), d1 = cut_R - StretchDistance(p1, r);
  const double L = std::hypot(p1[0] - p0[0], p1[1] - p0[1]);
  const double X =
      std::max({smax, std::abs(p0[0]), std::abs(p0[1]), std::abs(p1[0]), std::abs(p1[1])});
  return 0.5 * (d0 + d1 + L) + 0x1p-32 * (1.0 + X + cut_R) < t;
}

double LargestNode(const Reading3D &r)
{
  double m = 0.0;
  for (const double x : r.s)
  {
    m = std::max(m, std::abs(x));
  }
  return m;
}

// One piece k of A (label l, depth >= t) against B's pieces of its label (5.1, K5): every
// point at depth >= t within t of a partner whose direction is less than 90 deg away. A
// sub-piece whose rounded midpoint equals one of its ends cannot be halved: the piece is
// UNDECIDABLE and its pair refused by name as input (rulings P6-R42, P6-R45).
enum class Coverage : std::uint8_t
{
  kCovered,
  kNotCovered,
  kUndecidable
};
Coverage PieceCovered(const Reading3D &ra, std::size_t k, const Reading3D &rb,
                      const std::vector<std::size_t> &partners, double smax, double cut_R,
                      double t)
{
  const double *a = &ra.a[2 * k], *b = &ra.b[2 * k];
  std::vector<std::size_t> ok;  // the direction clause, once a piece
  for (const std::size_t q : partners)
  {
    if (DotSign(a, b, &rb.a[2 * q], &rb.b[2 * q]) > 0)
    {
      ok.push_back(q);
    }
  }
  const double h = t * 0.015625;  // t x KEY_MIN_SPLIT (1 / 64), exact
  std::vector<std::array<double, 4>> work = {{a[0], a[1], b[0], b[1]}};
  while (!work.empty())
  {
    const std::array<double, 4> w = work.back();
    work.pop_back();
    const double *p0 = &w[0], *p1 = &w[2];
    if (Pruned(p0, p1, ra, smax, cut_R, t))
    {
      continue;
    }
    bool any0 = false, any1 = false, both = false;
    for (const std::size_t q : ok)
    {
      const bool w0 = SegmentWithin(p0, &rb.a[2 * q], &rb.b[2 * q], t, 0.0);
      const bool w1 = SegmentWithin(p1, &rb.a[2 * q], &rb.b[2 * q], t, 0.0);
      any0 = any0 || w0;
      any1 = any1 || w1;
      both = both || (w0 && w1);
    }
    if ((!any0 && DepthAtLeast(p0, ra, cut_R, t)) ||
        (!any1 && DepthAtLeast(p1, ra, cut_R, t)))
    {
      return Coverage::kNotCovered;
    }
    if (!both && LongerThan(p0, p1, h))
    {
      const double m[2] = {0.5 * (p0[0] + p1[0]),
                           0.5 * (p0[1] + p1[1])};  // IEEE, as base 13
      if ((m[0] == p0[0] && m[1] == p0[1]) || (m[0] == p1[0] && m[1] == p1[1]))
      {
        return Coverage::kUndecidable;
      }
      work.push_back({m[0], m[1], p1[0], p1[1]});
      work.push_back({p0[0], p0[1], m[0], m[1]});
    }
  }
  return Coverage::kCovered;
}

// K4 (iii) from A to B (5.1): for every label of A's pieces at depth >= t, B holds a piece
// of it (else refused at once, as base 13), and each such piece of A is covered; the first
// piece not covered or undecidable gives the answer.
Coverage Covered(const Problem3D &A, const Reading3D &ra, const Problem3D &B,
                 const Reading3D &rb, double t, GroundRole role)
{
  std::set<int> labels;
  for (std::size_t k = 0; k < A.lab.size(); k++)
  {
    if (A.maxdepth[k] >= t)
    {
      labels.insert(RoleLabel(A.lab[k], role));
    }
  }
  const double smax = LargestNode(ra);
  for (const int l : labels)
  {
    std::vector<std::size_t> partners;
    for (std::size_t q = 0; q < B.lab.size(); q++)
    {
      if (RoleLabel(B.lab[q], role) == l)
      {
        partners.push_back(q);
      }
    }
    if (partners.empty())
    {
      return Coverage::kNotCovered;
    }
    for (std::size_t k = 0; k < A.lab.size(); k++)
    {
      if (A.maxdepth[k] >= t && RoleLabel(A.lab[k], role) == l)
      {
        const Coverage c = PieceCovered(ra, k, rb, partners, smax, A.cut_R, t);
        if (c != Coverage::kCovered)
        {
          return c;
        }
      }
    }
  }
  return Coverage::kCovered;
}

// Probe k of a reading at depth >= t (its depth read on the reading's own stretch).
std::array<bool, kProbeCount> ProbeDepths(const Problem3D &p, const Reading3D &r, double t)
{
  std::array<bool, kProbeCount> deep = {};
  for (int k = 0; k < kProbeCount; k++)
  {
    deep[k] = DepthAtLeast(ProbePoint(k).data(), r, p.cut_R, t);
  }
  return deep;
}

// ---- THE NARROW-FEATURE CLAUSE ON A 3D KEY (CLAUSE-3D v3; rulings P6-R52, P6-R56) ----

// THE CLAUSE'S EXACT PATH reads its inputs x 2^31 (a power of two: exact), so that its
// signs (degree <= 8) are exact in the expansions: on the clause's domain (zero or [2^-100,
// 2^90]) every component of a product of 8 differences is a multiple of 2^-968 and every
// value lies below 2^1000. The filter's running bound holds there for the same reason (no
// underflow).
constexpr double kClauseMax = 0x1p90, kClauseScale = 0x1p31;
constexpr std::array<int, 2> kGapC = {176, 177}, kStripC = {53, 54};  // TS-R6: c / eps

template <class T>
inline T Scaled(double x)
{
  return Lift<T>(x * kClauseScale);
}

template <class T>
inline T Sgn(int s)
{
  return Lift<T>(static_cast<double>(s));
}

// The frame of A's served piece a -> b (u = b - a) at a test point E (x = xi(E)).
struct Frame3D
{
  const double *a, *b, *E;
};

// (xi, eta) of X: ((X - a) . u, u x (X - a)), a similarity of factor |u| (degree 2).
template <class T>
std::array<T, 2> XiEta(const Frame3D &F, const double *X)
{
  const T ux = Scaled<T>(F.b[0]) - Scaled<T>(F.a[0]),
          uy = Scaled<T>(F.b[1]) - Scaled<T>(F.a[1]);
  const T dx = Scaled<T>(X[0]) - Scaled<T>(F.a[0]),
          dy = Scaled<T>(X[1]) - Scaled<T>(F.a[1]);
  return {dx * ux + dy * uy, ux * dy - uy * dx};
}

// A piece of either reading in the frame (C to D, v = D - C): its label and the signs of
// its frame vector (dxi = u . v, deta = u x v); crossed at x on a side, the sign of its
// height near x (its value's, else the side times its slope's).
struct Crossing3D
{
  const double *C, *D;
  int lab, dxi, deta, near;
};

// A crossing's height at x as a fraction: (eta_C (xi_D - x) + eta_D (x - xi_C), xi_D -
// xi_C).
template <class T>
std::array<T, 2> Height(const Frame3D &F, const Crossing3D &c)
{
  const auto [xc, ec] = XiEta<T>(F, c.C);
  const auto [xd, ed] = XiEta<T>(F, c.D);
  const T x = XiEta<T>(F, F.E)[0];
  return {ec * (xd - x) + ed * (x - xc), xd - xc};
}

// Its frame vector (u . v, u x v), degree 2.
template <class T>
std::array<T, 2> FrameVector(const Frame3D &F, const Crossing3D &c)
{
  const T ux = Scaled<T>(F.b[0]) - Scaled<T>(F.a[0]),
          uy = Scaled<T>(F.b[1]) - Scaled<T>(F.a[1]);
  const T vx = Scaled<T>(c.D[0]) - Scaled<T>(c.C[0]),
          vy = Scaled<T>(c.D[1]) - Scaled<T>(c.C[1]);
  return {ux * vx + uy * vy, ux * vy - uy * vx};
}

// The sign of a crossing's height at x; a value's sign near x on the side s.
int HeightSign(const Frame3D &F, const Crossing3D &c)
{
  return c.dxi * ExactSign([&]<class T>() { return Height<T>(F, c)[0]; });
}
inline int NearSign(int value, int slope, int s)
{
  return value != 0 ? value : s * slope;
}

// THE ORDER ALONG l NEAR x ON THE SIDE s (pairs._dist_key): |height|, then the slope of
// |height| away from x; 0: tied (one line on the sub-interval).
int CompareDistance(const Frame3D &F, const Crossing3D &c1, const Crossing3D &c2, int s)
{
  const int d = c1.dxi * c2.dxi;
  const int first =
      d * ExactSign(
              [&]<class T>()
              {
                const auto h1 = Height<T>(F, c1), h2 = Height<T>(F, c2);
                return Sgn<T>(c1.near) * h1[0] * h2[1] - Sgn<T>(c2.near) * h2[0] * h1[1];
              });
  return first != 0
             ? first
             : s * d *
                   ExactSign(
                       [&]<class T>()
                       {
                         const auto v1 = FrameVector<T>(F, c1), v2 = FrameVector<T>(F, c2);
                         return Sgn<T>(c1.near) * v1[1] * v2[0] -
                                Sgn<T>(c2.near) * v2[1] * v1[0];
                       });
}

// The crossings of least order (every tied one) by a three-way comparison.
template <class Cmp>
std::vector<Crossing3D> Nearest(const std::vector<Crossing3D> &xs, Cmp cmp)
{
  std::vector<Crossing3D> out;
  for (const auto &c : xs)
  {
    const int d = out.empty() ? -1 : cmp(c, out.front());
    if (d < 0)
    {
      out.assign(1, c);
    }
    else if (d == 0)
    {
      out.push_back(c);
    }
  }
  return out;
}

// THE FACING RULE (CLAUSE-3D v3, 1): the piece faces along u (sense 1) or against it (sense
// -1) within the width's angle acos(c0 / c1): c1^2 (u . v)^2 >= c0^2 |u|^2 |v|^2 (degree
// 4).
bool Faces(const Frame3D &F, const Crossing3D &c, const std::array<int, 2> &cc, int sense)
{
  return c.dxi == sense &&
         ExactSign(
             [&]<class T>()
             {
               const auto v = FrameVector<T>(F, c);
               const T c0 = Sgn<T>(cc[0]), c1 = Sgn<T>(cc[1]);
               return c1 * c1 * v[0] * v[0] - c0 * c0 * (v[0] * v[0] + v[1] * v[1]);
             }) >= 0;
}

// The sign of height^2 - (k t)^2 |u|^2 (the foot's window k = 1, the D gate k = c0; degree
// 8).
int HeightAgainst(const Frame3D &F, const Crossing3D &c, double t, int k)
{
  return ExactSign(
      [&]<class T>()
      {
        const auto h = Height<T>(F, c);
        const T ux = Scaled<T>(F.b[0]) - Scaled<T>(F.a[0]),
                uy = Scaled<T>(F.b[1]) - Scaled<T>(F.a[1]);
        const T kt = Sgn<T>(k) * Scaled<T>(t);
        return h[0] * h[0] - kt * kt * (ux * ux + uy * uy) * h[1] * h[1];
      });
}

// The difference of two heights at x, h1 - h2 = W / (d1 d2): W (degree 6).
template <class T>
T HeightDifference(const Frame3D &F, const Crossing3D &c1, const Crossing3D &c2)
{
  const auto h1 = Height<T>(F, c1), h2 = Height<T>(F, c2);
  return h1[0] * h2[1] - h2[0] * h1[1];
}

// The sign near x on the side s of h1 - h2 (its value's, else s times its slope's).
int NearDifference(const Frame3D &F, const Crossing3D &c1, const Crossing3D &c2, int s)
{
  const int d = c1.dxi * c2.dxi;
  const int value =
      d * ExactSign([&]<class T>() { return HeightDifference<T>(F, c1, c2); });
  const int slope = d * ExactSign(
                            [&]<class T>()
                            {
                              const auto v1 = FrameVector<T>(F, c1),
                                         v2 = FrameVector<T>(F, c2);
                              return v1[1] * v2[0] - v2[1] * v1[0];
                            });
  return NearSign(value, slope, s);
}

// THE PARTNERS' ORDER (nearest A's far point): |h_c - h_f|, then the slope of |h_c - h_f|
// away from x, for two partners c1, c2 of one far piece f (degree 8); 0: tied.
int ComparePartners(const Frame3D &F, const Crossing3D &f, const Crossing3D &c1,
                    const Crossing3D &c2, int s)
{
  const int n1 = NearDifference(F, c1, f, s), n2 = NearDifference(F, c2, f, s);
  const int d = c1.dxi * c2.dxi * f.dxi;
  const int first =
      d * ExactSign(
              [&]<class T>()
              {
                return Sgn<T>(n1) * HeightDifference<T>(F, c1, f) * Height<T>(F, c2)[1] -
                       Sgn<T>(n2) * HeightDifference<T>(F, c2, f) * Height<T>(F, c1)[1];
              });
  return first != 0
             ? first
             : s * d *
                   ExactSign(
                       [&]<class T>()
                       {
                         const auto v1 = FrameVector<T>(F, c1), v2 = FrameVector<T>(F, c2);
                         const auto vf = FrameVector<T>(F, f);
                         return Sgn<T>(n1) * (v1[1] * vf[0] - vf[1] * v1[0]) * v2[0] -
                                Sgn<T>(n2) * (v2[1] * vf[0] - vf[1] * v2[0]) * v1[0];
                       });
}

// THE RELATIVE TEST (pairs._rel_fails; one helper for the facing widths and the closest
// approach, P6-R59): at_most(k0, k1) decides k0 w_B <= k1 w_A (k0, k1 of one sign) in its
// caller's exact form; c0 max(w_A, w_B) <= c1 min(w_A, w_B) (both zero: it holds).
template <class AtMost>
bool RelativeWithin(AtMost at_most, const std::array<int, 2> &cc)
{
  return at_most(cc[0], cc[1]) && at_most(-cc[1], -cc[0]);
}

// THE TEST OF A FACING WIDTH (CLAUSE-3D v2, 6) at x: d_A = |h_f| and d_B = |h_c - h_q| both
// multiplied by |d_f d_c d_q| (P for d_B, Q for d_A; degree 8).
bool FacingWithin(const Frame3D &F, const Crossing3D &f, const Crossing3D &c,
                  const Crossing3D &q, const std::array<int, 2> &cc)
{
  const int sw = ExactSign([&]<class T>() { return HeightDifference<T>(F, c, q); });
  const int sf = ExactSign([&]<class T>() { return Height<T>(F, f)[0]; });
  const auto at_most = [&](int k0, int k1)  // k0 P - k1 Q <= 0
  {
    return ExactSign(
               [&]<class T>()
               {
                 const T P =
                     Sgn<T>(sw * f.dxi) * HeightDifference<T>(F, c, q) * Height<T>(F, f)[1];
                 const T Q = Sgn<T>(sf * c.dxi * q.dxi) * Height<T>(F, f)[0] *
                             Height<T>(F, c)[1] * Height<T>(F, q)[1];
                 return Sgn<T>(k0) * P - Sgn<T>(k1) * Q;
               }) <= 0;
  };
  return RelativeWithin(at_most, cc);
}

// The sign of (b - a) x (d - c), exactly (an orientation for c = a).
int CrossSign(const double *a, const double *b, const double *c, const double *d)
{
  return ExactSign(
      [&]<class T>()
      {
        return (Lift<T>(b[0]) - Lift<T>(a[0])) * (Lift<T>(d[1]) - Lift<T>(c[1])) -
               (Lift<T>(b[1]) - Lift<T>(a[1])) * (Lift<T>(d[0]) - Lift<T>(c[0]));
      });
}

// d([a, b], [c, d]) <= t: a proper crossing, or an end within t of the other segment.
bool SegmentsWithin(const double *a, const double *b, const double *c, const double *d,
                    double t)
{
  if (CrossSign(a, b, a, c) * CrossSign(a, b, a, d) < 0 &&
      CrossSign(c, d, c, a) * CrossSign(c, d, c, b) < 0)
  {
    return true;
  }
  return SegmentWithin(a, c, d, t, 0.0) || SegmentWithin(b, c, d, t, 0.0) ||
         SegmentWithin(c, a, b, t, 0.0) || SegmentWithin(d, a, b, t, 0.0);
}

// A candidate of THE CLOSEST APPROACH (pairs._end_foot): p to the end a (b null) or to its
// foot inside [a, b]; a = p is the distance 0 of a proper crossing.
struct Approach3D
{
  const double *p, *a, *b;
};

Approach3D EndFoot(const double *p, const double *a, const double *b)
{
  if ((a[0] == b[0] && a[1] == b[1]) || DotSign(a, p, a, b) <= 0)
  {
    return {p, a, nullptr};
  }
  return DotSign(b, p, a, b) >= 0 ? Approach3D{p, b, nullptr} : Approach3D{p, a, b};
}

// (N, M) of a candidate's squared distance N / M (pairs._nm): |p - a|^2 / 1 at an end,
// ((b - a) x (p - a))^2 / |b - a|^2 at a foot (degree 4 / 2; both scaled alike).
template <class T>
std::array<T, 2> ApproachNM(const Approach3D &x)
{
  const T wx = Scaled<T>(x.p[0]) - Scaled<T>(x.a[0]),
          wy = Scaled<T>(x.p[1]) - Scaled<T>(x.a[1]);
  if (!x.b)
  {
    return {wx * wx + wy * wy, Sgn<T>(1)};
  }
  const T ux = Scaled<T>(x.b[0]) - Scaled<T>(x.a[0]),
          uy = Scaled<T>(x.b[1]) - Scaled<T>(x.a[1]);
  const T cr = ux * wy - uy * wx;
  return {cr * cr, ux * ux + uy * uy};
}

// x's squared distance below y's (pairs._closer; degree 6).
bool Closer(const Approach3D &x, const Approach3D &y)
{
  return ExactSign(
             [&]<class T>()
             {
               const auto X = ApproachNM<T>(x), Y = ApproachNM<T>(y);
               return X[0] * Y[1] - Y[0] * X[1];
             }) < 0;
}

// THE CLOSEST APPROACH (pairs._approach; CLAUSE-3D v3, 6): the candidate of least squared
// distance between r's served pieces and the own-sheet pieces of any other conductor
// (ground, other); none when the key has none of either.
std::optional<Approach3D> ClosestApproach(const Problem3D &P, const Reading3D &r)
{
  std::optional<Approach3D> best;
  for (std::size_t i = 0; i < P.lab.size(); i++)
  {
    const double *a = &r.a[2 * i], *b = &r.b[2 * i];
    for (std::size_t j = 0; j < P.lab.size() && P.lab[i] == kKindServed; j++)
    {
      const double *c = &r.a[2 * j], *d = &r.b[2 * j];
      if (P.lab[j] != kKindGround && P.lab[j] != kKindOther)
      {
        continue;
      }
      if (CrossSign(a, b, a, c) * CrossSign(a, b, a, d) < 0 &&
          CrossSign(c, d, c, a) * CrossSign(c, d, c, b) < 0)
      {
        return Approach3D{a, a, nullptr};  // a proper crossing: the distance 0
      }
      for (const auto &x :
           {EndFoot(a, c, d), EndFoot(b, c, d), EndFoot(c, a, b), EndFoot(d, a, b)})
      {
        if (!best || Closer(x, *best))
        {
          best = x;
        }
      }
    }
  }
  return best;
}

// The D gate of a closest approach: the sign of N - (176 t)^2 M (degree 4).
int ApproachAgainst(const Approach3D &x, double t)
{
  return ExactSign(
      [&]<class T>()
      {
        const auto X = ApproachNM<T>(x);
        const T kt = Sgn<T>(kGapC[0]) * Scaled<T>(t);
        return X[0] - kt * kt * X[1];
      });
}

// q_A against q_B by THE RELATIVE TEST on squared distances: k0 sqrt(q_B) <= k1 sqrt(q_A)
// as sgn(k0) (k0^2 N_B M_A - k1^2 N_A M_B) <= 0 (k0, k1 of one sign; degree 6).
bool ApproachWithin(const Approach3D &qa, const Approach3D &qb)
{
  const auto at_most = [&](int k0, int k1)
  {
    return ExactSign(
               [&]<class T>()
               {
                 const auto A = ApproachNM<T>(qa), B = ApproachNM<T>(qb);
                 return Sgn<T>((k0 > 0) - (k0 < 0)) *
                        (Sgn<T>(k0 * k0) * B[0] * A[1] - Sgn<T>(k1 * k1) * A[0] * B[1]);
               }) <= 0;
  };
  return RelativeWithin(at_most, kGapC);
}

// The own-sheet pieces (label < 4) of reading r whose xi-range meets [0, |u|^2], u = b - a.
std::vector<Crossing3D> FramePieces(const Problem3D &P, const Reading3D &r, const double *a,
                                    const double *b)
{
  std::vector<Crossing3D> out;
  for (std::size_t e = 0; e < P.lab.size(); e++)
  {
    const double *C = &r.a[2 * e], *D = &r.b[2 * e];
    if (P.lab[e] < 4 && !(DotSign(a, C, a, b) < 0 && DotSign(a, D, a, b) < 0) &&
        !(DotSign(b, C, a, b) > 0 && DotSign(b, D, a, b) > 0))
    {
      out.push_back({C, D, P.lab[e], DotSign(C, D, a, b), CrossSign(a, b, C, D), 0});
    }
  }
  return out;
}

// The pieces crossed by the cut line at x = xi(E) on the side s (u . v != 0; s > 0: lo <= x
// < hi, s < 0: lo < x <= hi, lo and hi the ends' xi), each with its height's sign near x.
std::vector<Crossing3D> Crossings(const std::vector<Crossing3D> &pieces, const Frame3D &F,
                                  int s)
{
  std::vector<Crossing3D> out;
  for (const auto &p : pieces)
  {
    const double *lo = p.dxi > 0 ? p.C : p.D, *hi = p.dxi > 0 ? p.D : p.C;
    const int l = DotSign(F.E, lo, F.a, F.b), h = DotSign(F.E, hi, F.a, F.b);
    if (p.dxi != 0 && (s > 0 ? (l <= 0 && h > 0) : (l < 0 && h >= 0)))
    {
      out.push_back(p);
      out.back().near = NearSign(HeightSign(F, p), p.deta * p.dxi, s);
    }
  }
  return out;
}

// THE TEST AT x ON ITS SIDE s (pairs._narrow_at): per width (g: the out side, the gap's
// constants, cause 9; w: the in side, the strip's, cause 10) B's foot, A's far pieces and
// their partners, all facing within the width's angle; a failing cause sets its bit in
// fails.
void NarrowAt(const std::vector<Crossing3D> &PA, const std::vector<Crossing3D> &PB,
              const Frame3D &F, double t, GroundRole role, int s, unsigned &fails)
{
  const auto XA = Crossings(PA, F, s), XB = Crossings(PB, F, s);
  const auto order = [&](const Crossing3D &c1, const Crossing3D &c2)
  { return CompareDistance(F, c1, c2, s); };
  for (const auto &[side, cc, cause] :
       {std::tuple{-1, kGapC, 9}, std::tuple{1, kStripC, 10}})
  {
    std::vector<Crossing3D> feet, far;
    for (const auto &q : XB)
    {
      if (q.lab == kKindServed && Faces(F, q, cc, 1))
      {
        feet.push_back(q);
      }
    }
    const auto foot = Nearest(feet, order);
    if (foot.empty() || HeightAgainst(F, foot.front(), t, 1) > 0)
    {
      continue;
    }
    for (const auto &f : XA)
    {
      if (Faces(F, f, cc, -1) && f.near == side)
      {
        far.push_back(f);
      }
    }
    for (const auto &f : Nearest(far, order))
    {
      if (HeightAgainst(F, f, t, cc[0]) >= 0)
      {
        continue;  // the D gate: a width at D or above is t's alone
      }
      std::vector<Crossing3D> partners;
      for (const auto &c : XB)
      {
        if (Faces(F, c, cc, -1) && RoleLabel(c.lab, role) == RoleLabel(f.lab, role) &&
            DotSign(f.C, f.D, c.C, c.D) > 0 && SegmentsWithin(f.C, f.D, c.C, c.D, t))
        {
          partners.push_back(c);
        }
      }
      const auto nearer = [&](const Crossing3D &c1, const Crossing3D &c2)
      { return ComparePartners(F, f, c1, c2, s); };
      for (const auto &c : Nearest(partners, nearer))
      {
        for (const auto &q : foot)
        {
          if (NearDifference(F, c, q, s) == -side)
          {
            fails |= 1u << 8;  // B's partner behind its foot: a width below D against none
          }
          else if (!FacingWithin(F, f, c, q, cc))
          {
            fails |= 1u << cause;
          }
        }
      }
    }
  }
}

// ONE PASS (pairs._narrow_pass): every test point of every served piece of A of positive
// length, both ends at depth >= t: x = 0, |u|^2 and every end's xi strictly between of an
// own-sheet piece of A or B (one per xi), each side but outside [0, |u|^2].
void NarrowPass(const Problem3D &A, const Reading3D &ra, const Problem3D &B,
                const Reading3D &rb, double t, GroundRole role, unsigned &fails)
{
  for (std::size_t k = 0; k < A.lab.size(); k++)
  {
    const double *a = &ra.a[2 * k], *b = &ra.b[2 * k];
    if (A.lab[k] != kKindServed || (a[0] == b[0] && a[1] == b[1]) ||
        !DepthAtLeast(a, ra, A.cut_R, t) || !DepthAtLeast(b, ra, A.cut_R, t))
    {
      continue;
    }
    const auto PA = FramePieces(A, ra, a, b), PB = FramePieces(B, rb, a, b);
    std::vector<const double *> xs = {a};
    for (const auto *P : {&PA, &PB})
    {
      for (const auto &p : *P)
      {
        for (const double *E : {p.C, p.D})
        {
          if (DotSign(a, E, a, b) > 0 && DotSign(b, E, a, b) < 0)
          {
            xs.push_back(E);
          }
        }
      }
    }
    const auto before = [&](const double *E1, const double *E2)
    { return DotSign(E2, E1, a, b) < 0; };  // xi(E1) < xi(E2)
    std::sort(xs.begin() + 1, xs.end(), before);
    xs.erase(std::unique(xs.begin(), xs.end(), [&](const double *E1, const double *E2)
                         { return !before(E1, E2) && !before(E2, E1); }),
             xs.end());
    xs.push_back(b);
    for (std::size_t i = 0; i < xs.size(); i++)
    {
      for (const int s : {-1, 1})
      {
        if (s < 0 ? i > 0 : i + 1 < xs.size())
        {
          NarrowAt(PA, PB, Frame3D{a, b, xs[i]}, t, role, s, fails);
        }
      }
    }
  }
}

// THE NARROW-FEATURE CLAUSE ON A 3D KEY (pairs.narrow3d), both ways: kWithin when it holds;
// kInput for a coordinate or t beyond the clause's domain; else the first of
// kNarrowContent, kGapRel, kStripRel, kApproachRel met anywhere in the pair.
Cause3D NarrowClause3D(const Problem3D &A, const Reading3D &ra, const Problem3D &B,
                       const Reading3D &rb, double t, GroundRole role)
{
  const auto beyond = [](const std::vector<double> &v)
  {
    return std::any_of(v.begin(), v.end(),
                       [](double x) { return std::abs(x) > kClauseMax; });
  };
  if (!(t <= kClauseMax) || beyond(ra.a) || beyond(ra.b) || beyond(rb.a) || beyond(rb.b))
  {
    return Cause3D::kInput;
  }
  unsigned fails = 0;
  NarrowPass(A, ra, B, rb, t, role, fails);
  NarrowPass(B, rb, A, ra, t, role, fails);
  const auto qa = ClosestApproach(A, ra), qb = ClosestApproach(B, rb);
  if (qa && qb)  // one key none: no test (K4's), as a facing width's missing partner
  {
    for (const auto &[q0, q1] : {std::pair{*qa, *qb}, std::pair{*qb, *qa}})
    {
      if (ApproachAgainst(q0, t) < 0 && !ApproachWithin(q0, q1))
      {
        fails |= 1u << static_cast<int>(Cause3D::kApproachRel);  // each key's own pass
      }
    }
  }
  for (const Cause3D c : {Cause3D::kNarrowContent, Cause3D::kGapRel, Cause3D::kStripRel,
                          Cause3D::kApproachRel})
  {
    if (fails & (1u << static_cast<int>(c)))
    {
      return c;
    }
  }
  return Cause3D::kWithin;
}

}  // namespace

std::array<double, 2> ProbePoint(int k)
{
  static constexpr double X[6] = {-8.0, -4.0, -1.5, 1.5, 4.0, 8.0},
                          Y[4] = {-3.0, -1.0, 1.0, 3.0};
  return (k >= 0 && k < 24) ? std::array<double, 2>{X[k / 4], Y[k % 4]}
                            : std::array<double, 2>{0.0, 0.0};
}

std::array<int, 2> NonOwnConductors(const Problem3D &p, double t, GroundRole role)
{
  std::set<std::int32_t> c;
  for (std::size_t k = 0; k < p.cond.size(); k++)
  {
    if (p.maxdepth[k] >= t)
    {
      c.insert(p.cond[k]);
    }
  }
  const Reading3D &r = p.readings.front();  // the FIRST reading's probes (constants row 19)
  const auto deep = ProbeDepths(p, r, t);
  for (int k = 0; k < 2 * kProbeCount; k++)
  {
    if (deep[k / 2] && r.dn[k] > t && r.occ[k] >= 0)
    {
      c.insert(r.oc[k]);
    }
  }
  std::array<int, 2> n = {0, 0};
  for (const std::int32_t x : c)
  {
    const bool own = std::find(p.own.begin(), p.own.end(), x) != p.own.end();
    const bool ground = std::find(p.ground.begin(), p.ground.end(), x) != p.ground.end();
    n[role == GroundRole::kReferenceTestOnly && ground ? 0 : 1] += own ? 0 : 1;
  }
  return n;
}

std::string CheckProblem3D(const Problem3D &p)
{
  const std::size_t n = p.lab.size();
  if (p.cond.size() != n || p.maxdepth.size() != n)
  {
    return "pieces: lab, cond and maxdepth differ in size";
  }
  if (p.own.empty() || p.own.size() > 2 || p.readings.empty())
  {
    return "own holds 1 or 2 conductors and there is at least one reading";
  }
  if (!(p.cut_R > 0.0) || !InDomain(p.cut_R) || (!std::isnan(p.dz) && !InDomain(p.dz)))
  {
    return "cut_R or dz outside the input domain";
  }
  for (std::size_t k = 0; k < n; k++)
  {
    if (p.lab[k] >= 8 || std::isnan(p.maxdepth[k]))
    {
      return "piece " + std::to_string(k) + ": label above 7 or depth NaN";
    }
  }
  for (const double x : p.profile)
  {
    if (!std::isfinite(x))
    {
      return "profile: not finite";
    }
  }
  for (std::size_t i = 0; i < p.readings.size(); i++)
  {
    const Reading3D &r = p.readings[i];
    const std::string at = "reading " + std::to_string(i) + ": ";
    if (r.a.size() != 2 * n || r.b.size() != 2 * n)
    {
      return at + "pieces of another size";
    }
    if (r.s_off.size() < 2 || r.s_off.front() != 0 ||
        r.s_off.back() != static_cast<std::int64_t>(r.s.size() / 2) || r.s.size() % 2 != 0)
    {
      return at + "stretch offsets do not frame its nodes";
    }
    for (std::size_t j = 0; j + 1 < r.s_off.size(); j++)
    {
      if (r.s_off[j + 1] <= r.s_off[j])
      {
        return at + "a stretch polyline without a node";
      }
    }
    for (const auto *v : {&r.a, &r.b, &r.s})
    {
      if (!std::all_of(v->begin(), v->end(), InDomain))
      {
        return at + "a coordinate outside the input domain";
      }
    }
    for (int k = 0; k < 2 * kProbeCount; k++)
    {
      const int o = r.occ[k];
      if (!(o == kOccupancyUnread || o == kOccupancySubstrate || (o >= 0 && o <= 3)) ||
          std::isnan(r.dn[k]) || r.dn[k] < 0.0)
      {
        return at + "probe row " + std::to_string(k) + ": occupancy or distance not read";
      }
    }
  }
  return {};
}

namespace
{

// Within3D's decision; checked: both problems are known to pass CheckProblem3D (a pure
// check: the same answer at every call), which is then not run again.
Decision Within3DWith(const Problem3D &A, int ia, const Problem3D &B, int ib, double t,
                      GroundRole role, bool checked)
{
  const auto refuse = [](Cause3D c)
  { return Decision{false, static_cast<std::uint8_t>(c)}; };
  if (!(t > 0.0) || !InDomain(t) || ia < 0 || ib < 0 ||
      ia >= static_cast<int>(A.readings.size()) ||
      ib >= static_cast<int>(B.readings.size()) ||
      (!checked && (!CheckProblem3D(A).empty() || !CheckProblem3D(B).empty())))
  {
    return refuse(Cause3D::kInput);
  }
  if (A.kind != B.kind || A.profile != B.profile || std::isnan(A.dz) != std::isnan(B.dz) ||
      A.own.size() != B.own.size())
  {
    return refuse(Cause3D::kDiscrete);
  }
  if (!std::isnan(A.dz) &&
      !(ExactSign([&]<class T>() { return Lift<T>(A.dz) - Lift<T>(B.dz) - Lift<T>(t); }) <=
            0 &&
        ExactSign([&]<class T>() { return Lift<T>(B.dz) - Lift<T>(A.dz) - Lift<T>(t); }) <=
            0))
  {
    return refuse(Cause3D::kFacingGap);
  }
  if (NonOwnConductors(A, t, role) != NonOwnConductors(B, t, role))
  {
    return refuse(Cause3D::kGroups);
  }
  const Reading3D &ra = A.readings[ia], &rb = B.readings[ib];
  const auto deep_a = ProbeDepths(A, ra, t), deep_b = ProbeDepths(B, rb, t);
  for (int k = 0; k < 2 * kProbeCount; k++)
  {
    const bool both = deep_a[k / 2] && deep_b[k / 2] && ra.dn[k] > t && rb.dn[k] > t &&
                      ra.occ[k] != kOccupancyUnread && rb.occ[k] != kOccupancyUnread;
    if (both && RoleOccupancy(ra.occ[k], role) != RoleOccupancy(rb.occ[k], role))
    {
      return refuse(Cause3D::kOccupancy);
    }
  }
  const Coverage ab = Covered(A, ra, B, rb, t, role);
  if (ab != Coverage::kCovered)
  {
    return refuse(ab == Coverage::kUndecidable ? Cause3D::kInput : Cause3D::kPiecesAtoB);
  }
  const Coverage ba = Covered(B, rb, A, ra, t, role);
  if (ba != Coverage::kCovered)
  {
    return refuse(ba == Coverage::kUndecidable ? Cause3D::kInput : Cause3D::kPiecesBtoA);
  }
  const Cause3D narrow = NarrowClause3D(A, ra, B, rb, t, role);  // last (E1)
  return {narrow == Cause3D::kWithin, static_cast<std::uint8_t>(narrow)};
}

}  // namespace

Decision Within3D(const Problem3D &A, int ia, const Problem3D &B, int ib, double t,
                  GroundRole role)
{
  return Within3DWith(A, ia, B, ib, t, role, false);
}

Decision Within3DChecked(const Problem3D &A, int ia, const Problem3D &B, int ib, double t,
                         GroundRole role)
{
  return Within3DWith(A, ia, B, ib, t, role, true);
}

Decision Within3DAny(const Problem3D &A, const Problem3D &B, double t, GroundRole role)
{
  Decision d = {false, static_cast<std::uint8_t>(Cause3D::kInput)};
  for (int ia = 0; ia < static_cast<int>(A.readings.size()); ia++)
  {
    for (int ib = 0; ib < static_cast<int>(B.readings.size()); ib++)
    {
      d = Within3D(A, ia, B, ib, t, role);
      if (d.within || d.cause == static_cast<std::uint8_t>(Cause3D::kInput))
      {
        return d;
      }
    }
  }
  return d;
}

namespace
{

constexpr double kTMax = 0.05;           // KEY_T_MAX_R (constants row 6)
constexpr double kFinderQuantum = 1e-7;  // KEY_FINDER_QUANTUM_R (constants row 9)

// The finder's wider grid (constants row 12): x -16 .. 16 R by y -6 .. 6 R, step 2 R, x
// major.
std::array<double, 2> FinderGridPoint(int k)
{
  return {-16.0 + 2.0 * (k / 7), -6.0 + 2.0 * (k % 7)};
}
constexpr int kFinderGridCount = 17 * 7;

// The plain binary64 distance from p to piece k of a reading (the finder's number only).
double PieceDistance(const double *p, const Reading3D &r, std::size_t k)
{
  const double *a = &r.a[2 * k], *b = &r.b[2 * k];
  const double dx = b[0] - a[0], dy = b[1] - a[1], L2 = dx * dx + dy * dy;
  const double u =
      L2 > 0.0 ? std::clamp(((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / L2, 0.0, 1.0) : 0.0;
  return std::hypot(p[0] - (a[0] + u * dx), p[1] - (a[1] + u * dy));
}

// At n points: phi (to the stretch), then per label (merged by the role) the distance to
// its pieces capped at MODEL_CUT_R - phi - 2 T_MAX (the cap itself with no piece), label
// major.
template <class PointOf>
void FinderRows(const Problem3D &p, const Reading3D &r, GroundRole role, int n,
                PointOf point, std::vector<double> &phi, std::vector<double> &psi)
{
  const std::size_t psi0 = psi.size();
  std::vector<double> cap(n);
  for (int i = 0; i < n; i++)
  {
    phi.push_back(StretchDistance(point(i).data(), r));
    cap[i] = p.cut_R - phi.back() - 2.0 * kTMax;
  }
  for (int l = 0; l < 8; l++)
  {
    psi.insert(psi.end(), cap.begin(), cap.end());
  }
  for (std::size_t k = 0; k < p.lab.size(); k++)
  {
    const int l = RoleLabel(p.lab[k], role);
    for (int i = 0; i < n; i++)
    {
      double &v = psi[psi0 + static_cast<std::size_t>(l * n + i)];
      v = std::min(v, PieceDistance(point(i).data(), r, k));
    }
  }
}

}  // namespace

Finder3D FinderNumbers3D(const Problem3D &p, int i, GroundRole role)
{
  const Reading3D &r = p.readings.at(i);
  Finder3D f;
  FinderRows(p, r, role, kProbeCount, ProbePoint, f.V, f.Psi);
  f.V.push_back(std::isnan(p.dz) ? 0.0 : p.dz);
  std::vector<double> phix, psix;
  FinderRows(p, r, role, kFinderGridCount, FinderGridPoint, phix, psix);
  f.Psi.insert(f.Psi.end(), phix.begin(), phix.end());
  f.Psi.insert(f.Psi.end(), psix.begin(), psix.end());
  const auto deep = ProbeDepths(p, r, kTMax);
  for (int k = 0; k < 2 * kProbeCount; k++)
  {
    const bool decided = deep[k / 2] && r.dn[k] > kTMax && r.occ[k] != kOccupancyUnread;
    f.Oc.push_back(decided ? static_cast<std::int8_t>(RoleOccupancy(r.occ[k], role)) : -5);
  }
  return f;
}

bool FinderAdmits3D(const Finder3D &A, const Finder3D &B, double t)
{
  const double radius = t + 2.0 * kFinderQuantum;
  if (A.V.size() != B.V.size() || A.Psi.size() != B.Psi.size() ||
      A.Oc.size() != B.Oc.size())
  {
    return false;
  }
  for (std::size_t k = 0; k < A.V.size(); k++)
  {
    if (!(std::abs(A.V[k] - B.V[k]) <= radius))
    {
      return false;
    }
  }
  for (std::size_t k = 0; k < A.Psi.size(); k++)
  {
    if (!(std::abs(A.Psi[k] - B.Psi[k]) <= radius))
    {
      return false;
    }
  }
  for (std::size_t k = 0; k < A.Oc.size(); k++)
  {
    if (A.Oc[k] != -5 && B.Oc[k] != -5 && A.Oc[k] != B.Oc[k])
    {
      return false;
    }
  }
  return true;
}

namespace
{

template <class T>
void AppendBytes(std::string &s, const T &x)
{
  char b[sizeof(T)];
  std::memcpy(b, &x, sizeof(T));
  s.append(b, sizeof(T));
}

}  // namespace

std::string BucketKey3D(const Problem3D &p, double t, GroundRole role)
{
  std::string s;
  AppendBytes(s, p.kind);
  for (const double x : p.profile)
  {
    AppendBytes(s, x + 0.0);  // -0 reads +0: the comparison's equality
  }
  AppendBytes(s, static_cast<std::uint8_t>(!std::isnan(p.dz)));
  AppendBytes(s, static_cast<std::uint8_t>(p.own.size()));
  for (const int n : NonOwnConductors(p, t, role))
  {
    AppendBytes(s, static_cast<std::int32_t>(n));
  }
  return s;
}

std::string CheckSectionProblem(const SectionProblem &p)
{
  if (!(p.R > 0.0) || !(p.a > 0.0) || !InDomain(p.R) || !InDomain(p.a) ||
      !InDomain(p.kappa))
  {
    return "R, a or kappa outside the input domain (a NaN kappa has no section problem)";
  }
  if (p.facing == std::isnan(p.g) || (p.facing && !InDomain(p.g)) ||
      (!p.facing && !p.x0[1].empty()))
  {
    return "the facing sheet's gap and intervals disagree with its presence";
  }
  bool own_edge = false;
  for (int j = 0; j < 2; j++)
  {
    const std::size_t n = p.x0[j].size();
    if (p.x1[j].size() != n || p.kind[j].size() != n || p.group[j].size() != n)
    {
      return "sheet " + std::to_string(j) + ": interval arrays of other sizes";
    }
    for (std::size_t i = 0; i < n; i++)
    {
      const double x0 = p.x0[j][i], x1 = p.x1[j][i];
      if (!InDomain(x0) || !InDomain(x1) || !(x0 < x1) || x0 < -p.a || x1 > p.a ||
          (i > 0 && !(p.x1[j][i - 1] < x0)) || p.kind[j][i] < kKindOwn ||
          p.kind[j][i] > kKindOther)
      {
        return "sheet " + std::to_string(j) + ": interval " + std::to_string(i) +
               " not canonical";
      }
      own_edge = own_edge || (j == 0 && x0 == 0.0 && p.kind[j][i] == kKindOwn &&
                              p.group[j][i] == p.own_group);
    }
  }
  if (!own_edge)
  {
    return "no own interval of own_group at the own edge x0 == 0";
  }
  const std::size_t nw = p.wall_x.size();
  if (p.wall_sheet.size() != nw || p.wall_side.size() != nw || p.wall_depth.size() != nw)
  {
    return "wall arrays of other sizes";
  }
  for (std::size_t i = 0; i < nw; i++)
  {
    if (p.wall_sheet[i] > 1 || (p.wall_side[i] != 1 && p.wall_side[i] != -1) ||
        !InDomain(p.wall_x[i]) || !InDomain(p.wall_depth[i]))
    {
      return "wall " + std::to_string(i) + " not canonical";
    }
  }
  const std::size_t ni = p.image_x.size();
  if (p.image_h.size() != ni || p.image_parity.size() != ni)
  {
    return "image arrays of other sizes";
  }
  for (std::size_t i = 0; i < ni; i++)
  {
    if ((p.image_parity[i] != 1 && p.image_parity[i] != -1) || !InDomain(p.image_x[i]) ||
        !InDomain(p.image_h[i]))
    {
      return "image " + std::to_string(i) + " not canonical";
    }
  }
  return {};
}

namespace
{

// |x - y| <= t_R R, exactly (t = t_R x R is the exact product, 5.3).
bool AbsDiffWithin(double x, double y, double tR, double R)
{
  const auto side = [&](double u, double v)
  {
    return ExactSign([&]<class T>()
                     { return Lift<T>(u) - Lift<T>(v) - Lift<T>(tR) * Lift<T>(R); }) <= 0;
  };
  return side(x, y) && side(y, x);
}

// a - |x| - t_R R: its exact sign (the 2D depth clause).
int DepthSign(double x, double a, double tR, double R)
{
  return ExactSign(
      [&]<class T>()
      { return Lift<T>(a) - Lift<T>(std::abs(x)) - Lift<T>(tR) * Lift<T>(R); });
}

// One end as Within2D reads it (declared in the header: a reading keeps them).
using End2D = SectionEnd2D;

int RoleKind2D(int k, GroundRole role)
{
  return (role == GroundRole::kMerged && k == kKindGround) ? kKindOther : k;
}

std::array<std::vector<End2D>, 2> Ends2D(const SectionProblem &p, GroundRole role)
{
  std::array<std::vector<End2D>, 2> ends;
  for (int j = 0; j < 2; j++)
  {
    for (std::size_t i = 0; i < p.x0[j].size(); i++)
    {
      const int l = RoleKind2D(p.kind[j][i], role);
      const double x0 = p.x0[j][i], x1 = p.x1[j][i];
      if (-p.a < x0 && x0 < p.a)
      {
        const bool served = j == 0 && x0 == 0.0 && p.group[j][i] == p.own_group;
        ends[j].push_back({x0, 1, served ? kKindServed : l});
      }
      if (-p.a < x1 && x1 < p.a)
      {
        ends[j].push_back({x1, -1, l});
      }
    }
  }
  return ends;
}

// The groups whose metal reaches depth a - |x| >= t, by kind (cover_ref.groups, role 'k4'):
// (n GROUND groups other than the own, n OTHER groups); merged: (0, their sum).
std::array<int, 2> GroupCounts2D(const SectionProblem &p, double tR, GroundRole role)
{
  std::set<std::int32_t> ground, other;
  for (int j = 0; j < 2; j++)
  {
    for (std::size_t i = 0; i < p.x0[j].size(); i++)
    {
      const double x0 = p.x0[j][i], x1 = p.x1[j][i], a = p.a, R = p.R;
      const bool deep =
          ExactSign([&]<class T>()
                    { return Lift<T>(a) - Lift<T>(x0) - Lift<T>(tR) * Lift<T>(R); }) > 0 &&
          ExactSign([&]<class T>()
                    { return Lift<T>(x1) + Lift<T>(a) - Lift<T>(tR) * Lift<T>(R); }) > 0;
      const std::int32_t gr = p.group[j][i];
      if (deep && p.kind[j][i] == kKindGround && gr != p.own_group)
      {
        ground.insert(gr);
      }
      else if (deep && p.kind[j][i] == kKindOther)
      {
        other.insert(gr);
      }
    }
  }
  const int ng = static_cast<int>(ground.size()), no = static_cast<int>(other.size());
  return role == GroundRole::kMerged ? std::array<int, 2>{0, ng + no}
                                     : std::array<int, 2>{ng, no};
}

// The occupancy of sheet j at x: the kind of the interval holding it (x0 < x < x1), else
// SUBSTRATE (cover_ref.occ).
int Occupancy2D(const SectionProblem &p, int j, double x, GroundRole role)
{
  for (std::size_t i = 0; i < p.x0[j].size(); i++)
  {
    if (p.x0[j][i] < x && x < p.x1[j][i])
    {
      return RoleKind2D(p.kind[j][i], role);
    }
  }
  return kOccupancySubstrate;
}

// Every end of EA at depth a - |x| >= t has an end of EB of its label and side within t.
bool EndsCover(const std::vector<End2D> &EA, const std::vector<End2D> &EB, double a,
               double tR, double R)
{
  for (const End2D &e : EA)
  {
    if (DepthSign(e.x, a, tR, R) < 0)
    {
      continue;
    }
    bool found = false;
    for (const End2D &f : EB)
    {
      if (f.side == e.side && f.label == e.label && AbsDiffWithin(e.x, f.x, tR, R))
      {
        found = true;
        break;
      }
    }
    if (!found)
    {
      return false;
    }
  }
  return true;
}

}  // namespace

NarrowWidths ReadNarrowWidths(const SectionProblem &p)
{
  NarrowWidths w;
  for (std::size_t i = 0; i < p.x0[0].size(); i++)
  {
    const double x0 = p.x0[0][i], x1 = p.x1[0][i];
    if (-p.a < x1 && x1 < 0.0 && (!w.has_g || -x1 < w.g))
    {
      w.has_g = true;
      w.g = -x1;
    }
    if (x0 == 0.0 && x1 < p.a)
    {
      w.has_w = true;
      w.w = x1;
    }
  }
  return w;
}

namespace
{

// c |d - d'| <= min(d, d') with c = 176 (gap) or 53 (strip): (eps / c_TS-R6) = 1 / c,
// exactly.
bool RelativeWithin(double d, double d2, double c)
{
  const double m = std::min(d, d2);
  const auto side = [&](double u, double v)
  {
    return ExactSign([&]<class T>()
                     { return Lift<T>(c) * (Lift<T>(u) - Lift<T>(v)) - Lift<T>(m); }) <= 0;
  };
  return side(d, d2) && side(d2, d);
}

}  // namespace

NarrowCause NarrowClause(const NarrowWidths &A, const NarrowWidths &B, bool others_within_t,
                         double t_R, double R)
{
  if (A.has_g != B.has_g || A.has_w != B.has_w)
  {
    return NarrowCause::kContent;  // a width on one side only: not the same content
  }
  if (!others_within_t)
  {
    return NarrowCause::kOtherElement;
  }
  if (A.has_g && !RelativeWithin(A.g, B.g, 176.0))
  {
    return NarrowCause::kGapRel;
  }
  if (A.has_g && !AbsDiffWithin(A.g, B.g, t_R, R))
  {
    return NarrowCause::kGapT;
  }
  if (A.has_w && !RelativeWithin(A.w, B.w, 53.0))
  {
    return NarrowCause::kStripRel;
  }
  if (A.has_w && !AbsDiffWithin(A.w, B.w, t_R, R))
  {
    return NarrowCause::kStripT;
  }
  return NarrowCause::kNone;
}

namespace
{

// The steps sorted by (sheet, side, depth, x_w) (sections2d plan.wall_key's order, sheets
// by code: pairs are formed within equal (sheet, side, depth), so the decision is the
// same).
std::vector<std::tuple<int, int, double, double>> SortedWalls(const SectionProblem &p)
{
  std::vector<std::tuple<int, int, double, double>> w;
  for (std::size_t i = 0; i < p.wall_x.size(); i++)
  {
    w.emplace_back(p.wall_sheet[i], p.wall_side[i], p.wall_depth[i], p.wall_x[i]);
  }
  std::sort(w.begin(), w.end());
  return w;
}

std::vector<int> SortedParities(const SectionProblem &p)
{
  std::vector<int> v(p.image_parity.begin(), p.image_parity.end());
  std::sort(v.begin(), v.end());
  return v;
}

// Every image of A within t in x and in h of an image of B of its parity (E2 (c)).
bool ImagesCover(const SectionProblem &A, const SectionProblem &B, double tR, double R)
{
  for (std::size_t i = 0; i < A.image_x.size(); i++)
  {
    bool found = false;
    for (std::size_t k = 0; k < B.image_x.size() && !found; k++)
    {
      found = A.image_parity[i] == B.image_parity[k] &&
              AbsDiffWithin(A.image_x[i], B.image_x[k], tR, R) &&
              AbsDiffWithin(A.image_h[i], B.image_h[k], tR, R);
    }
    if (!found)
    {
      return false;
    }
  }
  return true;
}

}  // namespace

const std::vector<std::tuple<int, int, double, double>> &SectionReading2D::Walls() const
{
  if (!walls_)
  {
    walls_ = SortedWalls(*p_);
  }
  return *walls_;
}

const std::vector<int> &SectionReading2D::Parities() const
{
  if (!parities_)
  {
    parities_ = SortedParities(*p_);
  }
  return *parities_;
}

const std::array<int, 2> &SectionReading2D::Groups() const
{
  if (!groups_)
  {
    groups_ = GroupCounts2D(*p_, t_R_, role_);
  }
  return *groups_;
}

const std::array<std::vector<SectionEnd2D>, 2> &SectionReading2D::Ends() const
{
  if (!ends_)
  {
    ends_ = Ends2D(*p_, role_);
  }
  return *ends_;
}

bool SectionReading2D::NearEnd(int j, int k) const
{
  auto &near = near_[static_cast<std::size_t>(j)][static_cast<std::size_t>(k)];
  if (!near)
  {
    const double R = p_->R, x = k == 0 ? -R : (k == 1 ? 0.0 : R);
    bool near_end = false;
    for (const End2D &e : Ends()[static_cast<std::size_t>(j)])
    {
      near_end = near_end || AbsDiffWithin(x, e.x, t_R_, R);
    }
    near = near_end;
  }
  return *near;
}

int SectionReading2D::Occupancy(int j, int k) const
{
  auto &occupancy = occupancy_[static_cast<std::size_t>(j)][static_cast<std::size_t>(k)];
  if (!occupancy)
  {
    const double R = p_->R;
    occupancy = Occupancy2D(*p_, j, k == 0 ? -R : (k == 1 ? 0.0 : R), role_);
  }
  return *occupancy;
}

const NarrowWidths &SectionReading2D::Narrow() const
{
  if (!narrow_)
  {
    narrow_ = ReadNarrowWidths(*p_);
  }
  return *narrow_;
}

// Within2D's decision; checked: both problems are known to pass CheckSectionProblem (a
// pure check: the same answer at every call), which is then not run again. What the
// clauses read of one problem alone comes from its reading, in the clauses' own order.
Decision Within2DRead(const SectionReading2D &ra, const SectionReading2D &rb, bool checked)
{
  if (ra.ToleranceR() != rb.ToleranceR() || ra.Role() != rb.Role())
  {
    throw std::logic_error("identification v2 problems: two section readings of "
                           "different tolerances or roles");
  }
  const SectionProblem &A = ra.Problem(), &B = rb.Problem();
  const double t_R = ra.ToleranceR();
  const auto refuse = [](Cause2D c)
  { return Decision{false, static_cast<std::uint8_t>(c)}; };
  if (!(t_R > 0.0) || !InDomain(t_R) ||
      (!checked && (!CheckSectionProblem(A).empty() || !CheckSectionProblem(B).empty())))
  {
    return refuse(Cause2D::kInput);
  }
  const auto &wa = ra.Walls(), &wb = rb.Walls();
  bool same_steps = wa.size() == wb.size();
  for (std::size_t i = 0; same_steps && i < wa.size(); i++)
  {
    same_steps = std::get<0>(wa[i]) == std::get<0>(wb[i]) &&
                 std::get<1>(wa[i]) == std::get<1>(wb[i]) &&
                 std::get<2>(wa[i]) == std::get<2>(wb[i]);
  }
  if (A.disc != B.disc || A.R != B.R || A.a != B.a || A.facing != B.facing || !same_steps ||
      ra.Parities() != rb.Parities())
  {
    return refuse(Cause2D::kDiscrete);
  }
  const double R = A.R, a = A.a;  // equal in both: disc holds a and R
  if (A.facing && !AbsDiffWithin(A.g, B.g, t_R, R))
  {
    return refuse(Cause2D::kGap);
  }
  if (ra.Groups() != rb.Groups())
  {
    return refuse(Cause2D::kGroups);
  }
  const auto &ea = ra.Ends(), &eb = rb.Ends();
  const int sheets = A.facing ? 2 : 1;
  for (int j = 0; j < sheets; j++)
  {
    for (int k = 0; k < 3; k++)  // x = -R, 0, R (R is equal in both)
    {
      const bool near_end = ra.NearEnd(j, k) || rb.NearEnd(j, k);
      if (!near_end && ra.Occupancy(j, k) != rb.Occupancy(j, k))
      {
        return refuse(Cause2D::kOccupancy);
      }
    }
  }
  for (int j = 0; j < sheets; j++)
  {
    if (!EndsCover(ea[j], eb[j], a, t_R, R) || !EndsCover(eb[j], ea[j], a, t_R, R))
    {
      return refuse(j == 0 ? Cause2D::kOwnEnds : Cause2D::kFacingEnds);
    }
  }
  const auto curvature_side = [&](double u, double v)
  {
    return ExactSign(
               [&]<class T>()
               {
                 return (Lift<T>(u) - Lift<T>(v)) * Lift<T>(a) * Lift<T>(a) -
                        Lift<T>(2.0) * Lift<T>(t_R) * Lift<T>(R);
               }) <= 0;
  };
  if (!curvature_side(A.kappa, B.kappa) || !curvature_side(B.kappa, A.kappa))
  {
    return refuse(Cause2D::kCurvature);
  }
  for (std::size_t i = 0; i < wa.size(); i++)
  {
    if (!AbsDiffWithin(std::get<3>(wa[i]), std::get<3>(wb[i]), t_R, R))
    {
      return refuse(Cause2D::kWallOffsets);
    }
  }
  if (!ImagesCover(A, B, t_R, R) || !ImagesCover(B, A, t_R, R))
  {
    return refuse(Cause2D::kImages);
  }
  switch (NarrowClause(ra.Narrow(), rb.Narrow(), true, t_R, R))
  {
    case NarrowCause::kNone:
      return {true, static_cast<std::uint8_t>(Cause2D::kWithin)};
    case NarrowCause::kContent:
      return refuse(Cause2D::kNarrowContent);
    case NarrowCause::kGapRel:
      return refuse(Cause2D::kGapRel);
    case NarrowCause::kGapT:
      return refuse(Cause2D::kGapT);
    case NarrowCause::kStripRel:
      return refuse(Cause2D::kStripRel);
    case NarrowCause::kStripT:
      return refuse(Cause2D::kStripT);
    case NarrowCause::kOtherElement:  // not returned here: every other element held above
      break;
  }
  return refuse(Cause2D::kInput);
}

Decision Within2D(const SectionProblem &A, const SectionProblem &B, double t_R,
                  GroundRole role)
{
  return Within2DRead(SectionReading2D(A, t_R, role), SectionReading2D(B, t_R, role),
                      false);
}

Decision Within2DChecked(const SectionProblem &A, const SectionProblem &B, double t_R,
                         GroundRole role)
{
  return Within2DRead(SectionReading2D(A, t_R, role), SectionReading2D(B, t_R, role), true);
}

std::string BucketKey2D(const SectionProblem &p)
{
  std::string s;
  AppendBytes(s, static_cast<std::uint64_t>(p.disc.size()));
  s += p.disc;
  AppendBytes(s, static_cast<std::uint8_t>(p.facing));
  const auto walls = SortedWalls(p);
  AppendBytes(s, static_cast<std::uint64_t>(walls.size()));
  for (const auto &[sheet, side, depth, x_w] : walls)
  {
    AppendBytes(s, static_cast<std::int8_t>(sheet));
    AppendBytes(s, static_cast<std::int8_t>(side));
    AppendBytes(s, depth + 0.0);
  }
  const auto parities = SortedParities(p);
  AppendBytes(s, static_cast<std::uint64_t>(parities.size()));
  for (const int q : parities)
  {
    AppendBytes(s, static_cast<std::int8_t>(q));
  }
  return s;
}

std::array<std::vector<SectionEnd>, 2> SectionEnds(const SectionProblem &p, double t_R,
                                                   GroundRole role)
{
  std::array<std::vector<SectionEnd>, 2> out;
  const auto ends = Ends2D(p, role);
  for (std::size_t j = 0; j < 2; j++)
  {
    for (const End2D &e : ends[j])
    {
      out[j].push_back({e.x, e.side, e.label, DepthSign(e.x, p.a, t_R, p.R) >= 0,
                        e.label == kKindServed});
    }
  }
  return out;
}

std::string CheckStationSMP(const StationSMP &c)
{
  const std::size_t n = c.K.size();
  if (c.K_cause.size() != n || c.smp_off.size() != n + 1 || c.smp_off.front() != 0 ||
      c.smp_off.back() != static_cast<std::int64_t>(c.smp.size()))
  {
    return "StationSMP: columns of other sizes or offsets not framing the bytes";
  }
  for (std::size_t i = 0; i < n; i++)
  {
    const bool k80 = c.K[i] == 80, k160 = c.K[i] == 160;
    const bool none = c.K_cause[i] == static_cast<std::uint8_t>(KCause::kNone);
    if (c.smp_off[i + 1] <= c.smp_off[i] || !(k80 || k160) || k80 != none ||
        c.K_cause[i] > static_cast<std::uint8_t>(KCause::kUndecided))
    {
      return "StationSMP: station " + std::to_string(i) +
             " has no SMP bytes or K and K_cause disagree";
    }
  }
  return {};
}

double FilterDot(double x0, double y0, double x1, double y1)
{
  return x0 * y0 + x1 * y1;
}

std::array<double, 2> ErrorFreeProduct(double a, double b)
{
  std::array<double, 2> xy;
  TwoProduct(a, b, xy[0], xy[1]);
  return xy;
}

bool SegmentWithinExactly(const std::array<double, 2> &p, const std::array<double, 2> &a,
                          const std::array<double, 2> &b, double r)
{
  return SegmentWithin(p.data(), a.data(), b.data(), r, 0.0);
}

ExpansionTerms ExpansionKernel(ExpansionOp op, const std::vector<double> &e,
                               const std::vector<double> &f)
{
  const auto taken = [](const std::vector<double> &v)
  {
    Expansion x;
    for (const double t : v)
    {
      x.push_back(t);
    }
    return x;
  };
  const Expansion E = taken(e), F = taken(f);
  const Expansion h = [&]
  {
    switch (op)
    {
      case ExpansionOp::kSum:
        return Add(E, F);
      case ExpansionOp::kDifference:
        return Add(E, Neg(F));
      case ExpansionOp::kScale:
        return Scale(E, f.empty() ? 0.0 : f[0]);
      case ExpansionOp::kProduct:
        return Mul(E, F);
      case ExpansionOp::kNegation:
        break;
    }
    return Neg(E);
  }();
  return {std::vector<double>(h.begin(), h.end()), h.OnHeap()};
}

std::size_t ExpansionInlineTerms()
{
  return kInlineTerms;
}

namespace
{
// (x0 y0 + x1 y1 - w) z in a number type of the predicates.
template <class T>
T DotMinusTimes(double x0, double y0, double x1, double y1, double w, double z)
{
  return (Lift<T>(x0) * Lift<T>(y0) + Lift<T>(x1) * Lift<T>(y1) - Lift<T>(w)) * Lift<T>(z);
}
// z (x0 y0 + x1 y1 - w): the same polynomial with the factor first.
template <class T>
T TimesDotMinus(double z, double x0, double y0, double x1, double y1, double w)
{
  return Lift<T>(z) * (Lift<T>(x0) * Lift<T>(y0) + Lift<T>(x1) * Lift<T>(y1) - Lift<T>(w));
}
}  // namespace

FlaggedValue FlaggedDotMinusTimes(double x0, double y0, double x1, double y1, double w,
                                  double z)
{
  const Plain p = DotMinusTimes<Plain>(x0, y0, x1, y1, w, z);
  return {p.v, p.exact};
}

int ExactDotMinusTimesSign(double x0, double y0, double x1, double y1, double w, double z)
{
  return ExactSign([&]<class T>() { return DotMinusTimes<T>(x0, y0, x1, y1, w, z); });
}

FlaggedValue FlaggedTimesDotMinus(double z, double x0, double y0, double x1, double y1,
                                  double w)
{
  const Plain p = TimesDotMinus<Plain>(z, x0, y0, x1, y1, w);
  return {p.v, p.exact};
}

int ExactTimesDotMinusSign(double z, double x0, double y0, double x1, double y1, double w)
{
  return ExactSign([&]<class T>() { return TimesDotMinus<T>(z, x0, y0, x1, y1, w); });
}

}  // namespace palace::identv2
