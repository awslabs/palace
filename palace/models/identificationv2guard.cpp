// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2guard.hpp"

#include <algorithm>
#include <array>
#include <cfloat>
#include <charconv>
#include <cmath>
#include <initializer_list>
#include <numbers>
#include <stdexcept>
#include <string>
#include "models/identificationv2statementconstants.hpp"

namespace palace::identv2
{

namespace
{

// _plain(a, op, b) [Gh:71-80] and INCLUSIVE [Gh:83]: the comparison as written, and its
// answer at exact equality.
bool Plain(double a, CmpOp op, double b)
{
  switch (op)
  {
    case CmpOp::kLt:
      return a < b;
    case CmpOp::kLe:
      return a <= b;
    case CmpOp::kGt:
      return a > b;
    case CmpOp::kGe:
      return a >= b;
    case CmpOp::kEq:
      return a == b;
    case CmpOp::kNe:
      return a != b;
  }
  return false;
}

bool Inclusive(CmpOp op)
{
  return op == CmpOp::kLe || op == CmpOp::kGe || op == CmpOp::kEq;
}

// Python's max(x, y) of two floats: y only when y > x (a NaN first stays).
double PyMax(double x, double y)
{
  return (y > x) ? y : x;
}

constexpr double kRadToDeg = 180.0 / std::numbers::pi;

// A site's row names the helper its call uses (count is also arange's [Gh:155]).
void CheckHelper(SiteRef site, GuardHelper helper)
{
  const GuardHelper h = site.Info().helper;
  if (h != helper && !(helper == GuardHelper::kCount && h == GuardHelper::kArange))
  {
    throw std::logic_error("identification v2 guard: site " +
                           std::string(site.Info().call) +
                           " called through another helper");
  }
}

// numpy's broadcast size of a call's operands (absent ones skipped): a scalar or a
// one-element array takes any length; any other two lengths must agree (0 included).
std::size_t BroadcastSize(std::initializer_list<const Operand *> operands)
{
  std::size_t n = 1;
  for (const Operand *o : operands)
  {
    if (o && !o->IsScalar() && o->size() != 1)
    {
      if (n != 1 && o->size() != n)
      {
        throw std::invalid_argument("identification v2 guard: operands of unequal lengths");
      }
      n = o->size();
    }
  }
  return n;
}

// An operand per value for the record's sink (ruling P3-R20): n values, broadcast as the
// helper reads them; none (an empty span) when the helper hands none or no sink listens.
std::vector<double> PerValue(const GuardSink *sink, const Operand *v, std::size_t n)
{
  std::vector<double> out;
  for (std::size_t i = 0; sink && v && i < n; i++)
  {
    out.push_back((*v)[i]);
  }
  return out;
}

// A one-value factor for the record's sink: its value, or none (an empty span).
std::span<const double> OneOrNone(const std::optional<double> &v)
{
  return v ? std::span<const double>(&*v, 1) : std::span<const double>();
}

}  // namespace

double Degrees(double x)
{
  return x * kRadToDeg;
}

double NumpyMaximum(double a, double b)
{
  if (std::isnan(a) || std::isnan(b))
  {
    return std::isnan(a) ? a : b;
  }
  return (a < b || (a == b && std::signbit(a))) ? b : a;
}

bool NumpyLess(double a, double b)
{
  return a < b || (std::isnan(b) && !std::isnan(a));
}

double NumpyMinimum(double a, double b)
{
  if (std::isnan(a) || std::isnan(b))
  {
    return std::isnan(a) ? a : b;
  }
  return (b < a || (a == b && std::signbit(b))) ? b : a;
}

// begin() [Gh:29-36]: gL = 4096.0 * EPS * (X + R), in the file's order.
Guard::Guard(double X, GuardSink *sink)
  : X_(X), gL_(kGuardUlps * DBL_EPSILON * (X + kRStatementUm)), sink_(sink)
{
}

// guard(kind) [Gh:46-59].
double Guard::Of(GuardKind kind) const
{
  switch (kind)
  {
    case GuardKind::kL:
      return gL_;
    case GuardKind::kLR:
      return gL_ / kRStatementUm;
    case GuardKind::kA:
    case GuardKind::kU:
    case GuardKind::kUr:
      return gL_ / kGuardAngleScaleUm;
    case GuardKind::kD:
      return Degrees(gL_ / kGuardAngleScaleUm);
    case GuardKind::kN:
      break;
  }
  throw std::invalid_argument("identification v2 guard: kind N has no guard of its own");
}

// raised(kind, g0, F) [Gh:62-68]: np.maximum(g0, STATE['gL'] * u * F).
double Guard::Raised(GuardKind kind, double g0, std::optional<double> F) const
{
  if (!F)
  {
    return g0;
  }
  const double u = (kind == GuardKind::kD) ? Degrees(1.0) : 1.0;
  return NumpyMaximum(g0, gL_ * u * *F);
}

void Guard::Record(SiteRef site, std::span<const double> d, std::span<const double> g,
                   std::span<const double> g0, std::span<const double> ref, long flips,
                   bool scalar, std::span<const double> F, std::span<const double> b) const
{
  if (sink_)
  {
    sink_->OnCall(GuardCall{site, site.Kind(), d, g, g0, ref, flips, scalar, F, b});
  }
}

// _cmp1 [Gh:118-131]; round 19i's T0 [guard_r19i:187-188, 217] (R19I-R16): with a designed
// value t the file's tie offset eps states a SIDE, not a size: a op t, and within the guard
// of t the answer is (0 op eps).
bool Guard::Cmp(SiteRef site, double a, CmpOp op, double b, std::optional<double> t,
                double eps, std::optional<double> F) const
{
  CheckHelper(site, GuardHelper::kCmp);
  const GuardKind kind = site.Kind();
  b = t ? *t : b;
  const bool r = Plain(a, op, b);
  double g = Of(kind);
  if (kind == GuardKind::kUr)
  {
    g *= PyMax(std::abs(a), std::abs(b));
  }
  const double g0 = g;
  g = Raised(kind, g, F);
  const bool tie = t.has_value() || std::abs(eps) <= g;
  const double d = std::abs(a - b);
  const bool near = d <= g;
  const bool out = !near ? r : (tie ? Plain(0.0, op, eps) : Inclusive(op));
  const double ref = PyMax(std::abs(a), std::abs(b));
  Record(site, {&d, 1}, {&g, 1}, {&g0, 1}, {&ref, 1}, out != r, true, OneOrNone(F),
         {&b, 1});
  return out;
}

// cmp's element-wise path [Gh:100-114].
std::vector<std::uint8_t> Guard::Cmp(SiteRef site, const Operand &a, CmpOp op,
                                     const Operand &b, const CmpExtra &x) const
{
  CheckHelper(site, GuardHelper::kCmp);
  const GuardKind kind = site.Kind();
  const std::size_t n = BroadcastSize({&a, &b, &x.eps, x.scale ? &*x.scale : nullptr,
                                       x.t ? &*x.t : nullptr, x.F ? &*x.F : nullptr});
  const bool scalar = a.IsScalar() && b.IsScalar() && (!x.scale || x.scale->IsScalar()) &&
                      (!x.t || x.t->IsScalar()) && x.eps.IsScalar() &&
                      (!x.F || x.F->IsScalar());
  std::vector<std::uint8_t> out(n);
  std::vector<double> d(n), g(n), g0(n), ref(n);
  long flips = 0;
  for (std::size_t i = 0; i < n; i++)
  {
    const double bi = x.t ? (*x.t)[i] : b[i];  // T0 (round 19i): a op t
    const bool r = Plain(a[i], op, bi);
    ref[i] = NumpyMaximum(std::abs(a[i]), std::abs(bi));
    g0[i] = Of(kind) * (x.scale ? (*x.scale)[i] : 1.0);
    g0[i] = (kind == GuardKind::kUr) ? g0[i] * ref[i] : g0[i];
    g[i] = x.F ? Raised(kind, g0[i], (*x.F)[i]) : g0[i];
    const bool tie = x.t.has_value() || std::abs(x.eps[i]) <= g[i];
    d[i] = std::abs(a[i] - bi);
    out[i] = (d[i] <= g[i]) ? (tie ? Plain(0.0, op, x.eps[i]) : Inclusive(op)) : r;
    flips += (out[i] != static_cast<std::uint8_t>(r));
  }
  Record(site, d, g, g0, ref, flips, scalar, PerValue(sink_, x.F ? &*x.F : nullptr, n),
         PerValue(sink_, x.t ? &*x.t : &b, n));
  return out;
}

// count(site, q, h, how) [Gh:133-149], one value.
double Guard::Count(SiteRef site, double q, double h, CountHow how) const
{
  CheckHelper(site, GuardHelper::kCount);
  const double plain = (how == CountHow::kCeil)    ? std::ceil(q)
                       : (how == CountHow::kFloor) ? std::floor(q)
                                                   : std::trunc(q);
  const double rq = std::rint(q), d = std::abs(q - rq), g0 = 2.0 * gL_ / h;
  const double g = NumpyMaximum(g0, gL_ * (1.0 + std::abs(q)) / h), aq = std::abs(q);
  const double pin = (d <= g) ? rq : plain;
  Record(site, {&d, 1}, {&g, 1}, {&g0, 1}, {&aq, 1}, pin != plain, true);
  return pin;
}

// count's array path [Gh:133-149] (ceil and floor; int() takes one value).
std::vector<double> Guard::Count(SiteRef site, const Operand &q, double h,
                                 CountHow how) const
{
  CheckHelper(site, GuardHelper::kCount);
  if (how == CountHow::kInt)
  {
    throw std::invalid_argument("identification v2 guard: int() of an array");
  }
  const std::size_t n = q.size();
  std::vector<double> out(n), d(n), g(n), g0(n, 2.0 * gL_ / h), aq(n);
  long flips = 0;
  for (std::size_t i = 0; i < n; i++)
  {
    const double plain = (how == CountHow::kCeil) ? std::ceil(q[i]) : std::floor(q[i]);
    const double rq = std::rint(q[i]);
    d[i] = std::abs(q[i] - rq);
    aq[i] = std::abs(q[i]);
    g[i] = NumpyMaximum(g0[i], gL_ * (1.0 + aq[i]) / h);
    out[i] = (d[i] <= g[i]) ? rq : plain;
    flips += (out[i] != plain);
  }
  Record(site, d, g, g0, aq, flips, q.IsScalar());
  return out;
}

namespace
{

// np.arange(lo, hi, h) of binary64: n = ceil((hi - lo) / h) values lo, lo + h, then
// lo + i ((lo + h) - lo) (numpy's DOUBLE_fill).
std::vector<double> NumpyArange(double lo, double hi, double h,
                                std::size_t limit = SIZE_MAX)
{
  const double q = std::ceil((hi - lo) / h);
  const std::size_t n = std::min(q > 0.0 ? static_cast<std::size_t>(q) : 0, limit);
  std::vector<double> v(n);
  const double delta = (lo + h) - lo;
  for (std::size_t i = 0; i < n; i++)
  {
    v[i] = (i == 0) ? lo : (i == 1 ? lo + h : lo + static_cast<double>(i) * delta);
  }
  return v;
}

}  // namespace

// arange(site, lo, hi, h) [Gh:152-160].
std::vector<double> Guard::Arange(SiteRef site, double lo, double hi, double h) const
{
  CheckHelper(site, GuardHelper::kArange);
  std::vector<double> plain = NumpyArange(lo, hi, h);
  const double c = Count(site, (hi - lo) / h, h, CountHow::kCeil);
  const std::size_t n = c > 0.0 ? static_cast<std::size_t>(c) : 0;
  if (n <= plain.size())
  {
    plain.resize(n);
    return plain;
  }
  return NumpyArange(lo, hi + h, h, n);
}

// Python's round(x, nd), nd >= 0: the exact binary value rounded to nd decimals, ties to
// even, then the nearest binary64 (CPython's dtoa route; never rint(x 10^nd) / 10^nd).
double PyRound(double x, int nd)
{
  if (!std::isfinite(x) || nd < 0 || nd > 323)
  {
    if (nd < 0)
    {
      throw std::invalid_argument("identification v2: round() to negative digits");
    }
    return x;
  }
  std::array<char, 640> buffer{};
  const auto written = std::to_chars(buffer.data(), buffer.data() + buffer.size(), x,
                                     std::chars_format::fixed, nd);
  double y = 0.0;
  const auto read = std::from_chars(buffer.data(), written.ptr, y);
  if (written.ec != std::errc() || read.ec != std::errc())
  {
    throw std::runtime_error("identification v2: round() could not be formed");
  }
  return y;
}

// round_(site, x, nd, kind, F) [Gh:163-176].
double Guard::Round(SiteRef site, double x, std::optional<int> nd,
                    std::optional<double> F) const
{
  CheckHelper(site, GuardHelper::kRound);
  const GuardKind kind = site.Kind();
  const double plain = nd ? PyRound(x, *nd) : std::rint(x);
  const double p10 = std::pow(10.0, nd ? *nd : 0);
  const double y = x * p10, k = std::floor(y);
  const double d = std::abs(y - (k + 0.5)), g0 = Of(kind) * p10;
  const double g = Raised(kind, Of(kind), F) * p10;
  const double r = (std::fmod(k, 2.0) == 0.0) ? k : k + 1.0;
  const double pin = (d > g) ? plain : (nd ? r / p10 : r);
  const double ay = std::abs(y);
  Record(site, {&d, 1}, {&g, 1}, {&g0, 1}, {&ay, 1}, pin != plain, true, OneOrNone(F));
  return pin;
}

namespace
{

// np.sign of binary64: 1, -1, 0 (+0 for either zero), a NaN itself.
double NumpySign(double x)
{
  return x > 0 ? 1.0 : (x < 0 ? -1.0 : (x == 0 ? 0.0 : x));
}

}  // namespace

// sign(site, x, kind, F) [Gh:179-190], one value.
double Guard::Sign(SiteRef site, double x, std::optional<double> F) const
{
  CheckHelper(site, GuardHelper::kSign);
  const GuardKind kind = site.Kind();
  const double plain = NumpySign(x), fx = std::abs(x), g0 = Of(kind);
  const double g = Raised(kind, g0, F);
  const double pin = (fx <= g) ? 0.0 * plain : plain;
  Record(site, {&fx, 1}, {&g, 1}, {&g0, 1}, {&fx, 1}, pin != plain, true, OneOrNone(F));
  return pin;
}

// sign's array path [Gh:179-190].
std::vector<double> Guard::Sign(SiteRef site, const Operand &x,
                                const std::optional<Operand> &F) const
{
  CheckHelper(site, GuardHelper::kSign);
  const GuardKind kind = site.Kind();
  const std::size_t n = BroadcastSize({&x, F ? &*F : nullptr});
  std::vector<double> out(n), fx(n), g(n), g0(n, Of(kind));
  long flips = 0;
  for (std::size_t i = 0; i < n; i++)
  {
    const double plain = NumpySign(x[i]);
    fx[i] = std::abs(x[i]);
    g[i] = F ? Raised(kind, g0[i], (*F)[i]) : g0[i];
    out[i] = (fx[i] <= g[i]) ? 0.0 * plain : plain;
    flips += (out[i] != plain);
  }
  Record(site, fx, g, g0, fx, flips, x.IsScalar() && (!F || F->IsScalar()),
         PerValue(sink_, F ? &*F : nullptr, n));
  return out;
}

// Python's x % T and np.mod(x, T) of binary64: fmod, moved to T's side, a zero with T's
// sign.
double NumpyMod(double x, double T)
{
  double m = std::fmod(x, T);
  if (m != 0.0)
  {
    if ((T < 0) != (m < 0))
    {
      m += T;
    }
  }
  else
  {
    m = std::copysign(0.0, T);
  }
  return m;
}

// mod(site, x, T, kind, py, F) [Gh:193-207], one value (x % T and np.mod agree on
// binary64).
double Guard::Mod(SiteRef site, double x, double T, std::optional<double> F) const
{
  CheckHelper(site, GuardHelper::kMod);
  const GuardKind kind = site.Kind();
  const double fr = NumpyMod(x, T), d = std::abs(T - fr), g0 = Of(kind);
  const double g = Raised(kind, g0, F), afr = std::abs(fr);
  Record(site, {&d, 1}, {&g, 1}, {&g0, 1}, {&afr, 1}, d <= g, true);
  return (d <= g) ? fr - T : fr;
}

// mod's array path [Gh:193-207].
std::vector<double> Guard::Mod(SiteRef site, const Operand &x, double T,
                               const std::optional<Operand> &F) const
{
  CheckHelper(site, GuardHelper::kMod);
  const GuardKind kind = site.Kind();
  const std::size_t n = BroadcastSize({&x, F ? &*F : nullptr});
  std::vector<double> out(n), d(n), g(n), g0(n, Of(kind)), afr(n);
  long inside = 0;
  for (std::size_t i = 0; i < n; i++)
  {
    const double fr = NumpyMod(x[i], T);
    d[i] = std::abs(T - fr);
    g[i] = F ? Raised(kind, g0[i], (*F)[i]) : g0[i];
    afr[i] = std::abs(fr);
    out[i] = (d[i] <= g[i]) ? fr - T : fr;
    inside += (d[i] <= g[i]);
  }
  Record(site, d, g, g0, afr, inside, x.IsScalar() && (!F || F->IsScalar()));
  return out;
}

// half_turn(site, wrapped, raw, F, phis) [Gh:210-231].
double Guard::HalfTurn(SiteRef site, SiteRef sign_site, double wrapped, double raw,
                       double F, std::span<const double> phis) const
{
  CheckHelper(site, GuardHelper::kHalfTurn);
  if (sign_site.Info().call != std::string(site.Info().call) + "r")
  {
    throw std::logic_error(
        "identification v2 guard: half_turn's sign site is not site + 'r'");
  }
  const double g0 = Of(GuardKind::kA), g = Raised(GuardKind::kA, g0, F);
  const double d = std::abs(std::numbers::pi - std::abs(wrapped));
  if (d > g)
  {
    return wrapped;
  }
  const double sg = Sign(sign_site, raw, F);
  const double out = (sg >= 0) ? std::numbers::pi : -std::numbers::pi;
  if (sink_)
  {
    bool tip = false;
    for (const double phi : phis)
    {
      tip = tip || (std::abs(std::numbers::pi - std::abs(phi)) <= g);
    }
    sink_->OnHalfTurn(HalfTurnCall{site, wrapped, raw, F, g, g0, d / g, out, sg == 0, tip,
                                   out != wrapped});
    const double aw = std::abs(wrapped);
    Record(site, {&d, 1}, {&g, 1}, {&g0, 1}, {&aw, 1}, out != wrapped, true, {&F, 1});
  }
  return out;
}

namespace
{

// np.searchsorted(a, v, side) on a sorted (NaN last).
std::size_t NumpySearchSorted(std::span<const double> a, double v, SearchSide side)
{
  const auto it = (side == SearchSide::kLeft)
                      ? std::partition_point(a.begin(), a.end(),
                                             [v](double x) { return NumpyLess(x, v); })
                      : std::partition_point(a.begin(), a.end(),
                                             [v](double x) { return !NumpyLess(v, x); });
  return static_cast<std::size_t>(it - a.begin());
}

}  // namespace

// searchsorted(site, a, v, side, kind, F) [Gh:233-246].
std::vector<std::size_t> Guard::SearchSorted(SiteRef site, std::span<const double> a,
                                             const Operand &v, SearchSide side,
                                             const std::optional<Operand> &F) const
{
  CheckHelper(site, GuardHelper::kSearchSorted);
  const GuardKind kind = site.Kind();
  const std::size_t n = BroadcastSize({&v, F ? &*F : nullptr}), m = a.size();
  std::vector<std::size_t> out(n);
  std::vector<double> d(n), g(n), g0(n, Of(kind)), av(n);
  long flips = 0;
  for (std::size_t j = 0; j < n; j++)
  {
    const std::size_t plain = NumpySearchSorted(a, v[j], side);
    g[j] = F ? Raised(kind, g0[j], (*F)[j]) : g0[j];
    out[j] =
        NumpySearchSorted(a, side == SearchSide::kLeft ? v[j] - g[j] : v[j] + g[j], side);
    flips += (out[j] != plain);
    av[j] = std::abs(v[j]);
    if (m)
    {
      const std::size_t i =
          std::clamp<std::size_t>(plain, 1, std::max<std::size_t>(m - 1, 1));
      d[j] =
          NumpyMinimum(std::abs(a[std::min(i, m - 1)] - v[j]), std::abs(a[i - 1] - v[j]));
    }
  }
  if (m)
  {
    Record(site, d, g, g0, av, flips, v.IsScalar() && (!F || F->IsScalar()),
           PerValue(sink_, F ? &*F : nullptr, n));
  }
  return out;
}

namespace
{

// numpy's max of the values at the candidates: a NaN propagates; no candidate is an error.
double NumpyMaxAt(std::span<const double> v, const std::vector<std::size_t> &cand,
                  double sense)
{
  if (cand.empty())
  {
    throw std::runtime_error("identification v2 guard: argmin0 has no candidate left");
  }
  double m = sense * v[cand[0]];
  for (const std::size_t c : cand)
  {
    m = NumpyMaximum(m, sense * v[c]);
  }
  return m;
}

// One key of argmin0 [Gh:266-272]: the candidates whose sense x value is within the key's
// guard of the largest (a key's factors raise its guard: the largest over the candidates).
std::vector<std::size_t> NarrowByKey(const Guard &guard, const ArgMinKey &key,
                                     const std::vector<std::size_t> &cand)
{
  const double sense = key.sense;
  double gk = key.kind ? guard.Of(*key.kind) : 0.0;
  if (!key.factors.empty() && key.kind && !cand.empty())
  {
    const double g0 = gk;
    gk = guard.Raised(*key.kind, g0, key.factors[cand[0]]);
    for (const std::size_t c : cand)
    {
      gk = NumpyMaximum(gk, guard.Raised(*key.kind, g0, key.factors[c]));
    }
  }
  const double vmax = NumpyMaxAt(key.values, cand, sense);
  std::vector<std::size_t> kept;
  for (const std::size_t c : cand)
  {
    if (sense * key.values[c] >= vmax - gk)
    {
      kept.push_back(c);
    }
  }
  return kept;
}

// The ties of argmin0 [Gh:263-273]: per point within the guard g of the smallest, the
// candidates within g of it, narrowed key by key; the first left wins.
std::vector<std::size_t> ArgMin0Ties(const Guard &guard, std::span<const double> dd,
                                     std::size_t candidates, const std::vector<double> &lo,
                                     const std::vector<double> &gap, double g,
                                     std::span<const ArgMinKey> keys,
                                     std::vector<std::size_t> out)
{
  const std::size_t points = lo.size();
  for (std::size_t j = 0; j < points; j++)
  {
    if (!(gap[j] <= g))
    {
      continue;
    }
    std::vector<std::size_t> cand;
    for (std::size_t i = 0; i < candidates; i++)
    {
      if (dd[i * points + j] - lo[j] <= g)
      {
        cand.push_back(i);
      }
    }
    for (const ArgMinKey &key : keys)
    {
      cand = NarrowByKey(guard, key, cand);
      if (cand.size() == 1)
      {
        break;
      }
    }
    out[j] = cand.at(0);
  }
  return out;
}

// The ties of sort_by [Gh:289-297]: runs of neighbours within g, each ordered by tie_less,
// then by key (stable).
std::vector<std::size_t>
SortByTies(const std::vector<std::size_t> &out, std::span<const double> keys,
           const std::vector<double> &diff, double g,
           const std::function<bool(std::size_t, std::size_t)> &tie_less)
{
  std::vector<std::size_t> pin(out);
  std::size_t start = 0;
  for (std::size_t i = 1; i <= out.size(); i++)
  {
    if (i < out.size() && diff[i - 1] <= g)
    {
      continue;
    }
    std::stable_sort(pin.begin() + start, pin.begin() + i,
                     [&](std::size_t a, std::size_t b)
                     {
                       if (tie_less(a, b) || tie_less(b, a))
                       {
                         return tie_less(a, b);
                       }
                       return keys[a] < keys[b];
                     });
    start = i;
  }
  return pin;
}

}  // namespace

// argmin0 [Gh:249-276].
std::vector<std::size_t> Guard::ArgMin0(SiteRef site, std::span<const double> dd,
                                        std::size_t candidates,
                                        std::span<const ArgMinKey> keys) const
{
  CheckHelper(site, GuardHelper::kArgMin0);
  const GuardKind kind = site.Kind();
  const std::size_t points = candidates ? dd.size() / candidates : 0;
  std::vector<std::size_t> plain(points, 0);
  std::vector<double> lo(points), gap(points), alo(points), g(points, Of(kind));
  for (std::size_t j = 0; j < points; j++)
  {
    std::vector<double> col(candidates);
    for (std::size_t i = 0; i < candidates; i++)
    {
      col[i] = dd[i * points + j];
      const double best = col[plain[j]];
      plain[j] =
          (!std::isnan(best) && (std::isnan(col[i]) || col[i] < best)) ? i : plain[j];
    }
    std::sort(col.begin(), col.end(), [](double a, double b) { return NumpyLess(a, b); });
    lo[j] = candidates ? col[0] : 0.0;
    gap[j] = candidates > 1 ? col[1] - col[0] : 0.0;
    alo[j] = std::abs(lo[j]);
  }
  if (candidates < 2)
  {
    return plain;
  }
  std::vector<std::size_t> out =
      ArgMin0Ties(*this, dd, candidates, lo, gap, g[0], keys, plain);
  long flips = 0;
  for (std::size_t j = 0; j < points; j++)
  {
    flips += (out[j] != plain[j]);
  }
  std::vector<double> F;  // the record's F: the keys' factors in key order, as handed in
  for (std::size_t k = 0; sink_ && k < keys.size(); k++)
  {
    F.insert(F.end(), keys[k].factors.begin(), keys[k].factors.end());
  }
  Record(site, gap, g, {}, alo, flips, false, F);
  return out;
}

// sort_by [Gh:278-306].
std::vector<std::size_t>
Guard::SortBy(SiteRef site, std::span<const double> keys,
              const std::function<bool(std::size_t, std::size_t)> &tie_less) const
{
  CheckHelper(site, GuardHelper::kSortBy);
  const GuardKind kind = site.Kind();
  const std::size_t n = keys.size();
  std::vector<std::size_t> out(n);
  for (std::size_t i = 0; i < n; i++)
  {
    if (std::isnan(keys[i]))
    {
      throw std::invalid_argument("identification v2 guard: sort_by of a NaN key");
    }
    out[i] = i;
  }
  std::stable_sort(out.begin(), out.end(),
                   [&](std::size_t a, std::size_t b) { return keys[a] < keys[b]; });
  if (n < 2)
  {
    return out;
  }
  const double g = Of(kind);
  std::vector<double> diff(n - 1), ref(n - 1), gs(n - 1, g);
  for (std::size_t i = 0; i + 1 < n; i++)
  {
    diff[i] = keys[out[i + 1]] - keys[out[i]];
    ref[i] = std::abs(keys[out[i + 1]]);
  }
  std::vector<std::size_t> pin = SortByTies(out, keys, diff, g, tie_less);
  Record(site, diff, gs, {}, ref, pin != out, false);
  return pin;
}

}  // namespace palace::identv2
