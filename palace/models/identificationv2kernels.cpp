// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2kernels.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>
#include "models/identificationv2sites.hpp"
#include "models/identificationv2sitesp2.hpp"

namespace palace::identv2
{

namespace
{

// numpy's pairwise_sum of binary64 (loops_utils.h): below 8 a sequential sum from 0, up to
// 128 eight partial sums combined as a tree, above it two halves.
double PairwiseSum(const double *a, std::size_t n)
{
  if (n < 8)
  {
    double res = 0.0;
    for (std::size_t i = 0; i < n; i++)
    {
      res += a[i];
    }
    return res;
  }
  if (n <= 128)
  {
    double r[8];
    std::copy(a, a + 8, r);
    std::size_t i = 8;
    for (; i < n - (n % 8); i += 8)
    {
      for (std::size_t j = 0; j < 8; j++)
      {
        r[j] += a[i + j];
      }
    }
    double res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
    for (; i < n; i++)
    {
      res += a[i];
    }
    return res;
  }
  std::size_t n2 = n / 2;
  n2 -= n2 % 8;
  return PairwiseSum(a, n2) + PairwiseSum(a + n2, n - n2);
}

// The partials of one exact sum (MINORS-OWED 109): 32 inline (a double's expansion rarely
// holds more), the heap only beyond, so a common sum allocates nothing.
class Partials
{
public:
  double *data() { return heap_.empty() ? local_.data() : heap_.data(); }
  const double *data() const { return heap_.empty() ? local_.data() : heap_.data(); }
  std::size_t size() const { return n_; }
  void Truncate(std::size_t n) { n_ = n; }
  void PushBack(double x)
  {
    if (heap_.empty() && n_ == local_.size())
    {
      heap_.assign(local_.begin(), local_.end());  // the one spill: the heap holds them
    }
    if (!heap_.empty())
    {
      heap_.resize(n_ + 1);
    }
    data()[n_++] = x;
  }

private:
  std::array<double, 32> local_;
  std::vector<double> heap_;
  std::size_t n_ = 0;
};

// Shewchuk's grow-expansion, as Python's math.fsum: adds x to the exact expansion p (non-
// overlapping partials of increasing magnitude); false when a partial overflows.
bool GrowPartials(Partials &p, double x)
{
  double *q = p.data();
  std::size_t i = 0;
  for (std::size_t j = 0; j < p.size(); j++)
  {
    double y = q[j];
    if (std::abs(x) < std::abs(y))
    {
      std::swap(x, y);
    }
    const double hi = x + y;
    const double lo = y - (hi - x);
    if (lo != 0.0)
    {
      q[i++] = lo;
    }
    x = hi;
  }
  p.Truncate(i);
  if (x != 0.0 && !std::isfinite(x))
  {
    return false;
  }
  if (x != 0.0)
  {
    p.PushBack(x);
  }
  return true;
}

// The partials' exact sum rounded once, half to even (math.fsum's last step); +0.0 if none.
double RoundPartials(const Partials &partials)
{
  const double *p = partials.data();
  std::size_t n = partials.size();
  double hi = 0.0, lo = 0.0;
  if (n == 0)
  {
    return hi;
  }
  hi = p[--n];
  while (n > 0)
  {
    const double x = hi, y = p[--n];
    hi = x + y;
    lo = y - (hi - x);
    if (lo != 0.0)
    {
      break;
    }
  }
  if (n > 0 && ((lo < 0.0 && p[n - 1] < 0.0) || (lo > 0.0 && p[n - 1] > 0.0)))
  {
    const double y = lo * 2.0, x = hi + y;
    hi = (y == x - hi) ? x : hi;
  }
  return hi;
}

// The IEEE answer of items not all finite (math.fsum's special sum; its one error, +inf
// with -inf, is NaN in the file's np.sum fallback).
double NonFiniteSum(std::span<const double> items)
{
  constexpr double inf = std::numeric_limits<double>::infinity();
  bool nan = false, pos = false, neg = false;
  for (const double x : items)
  {
    nan = nan || std::isnan(x);
    pos = pos || x == inf;
    neg = neg || x == -inf;
  }
  return (nan || (pos && neg)) ? std::numeric_limits<double>::quiet_NaN()
                               : (pos ? inf : -inf);
}

bool AllFinite(std::span<const double> items)
{
  return std::all_of(items.begin(), items.end(), [](double x) { return std::isfinite(x); });
}

// Fsum's fast path (EXACT-SUM note of S-C): when every item is finite and the largest
// exponent field of a non-zero item + the bits of the count is at most 2044, no partial of
// the grow can overflow (each value < 1.0001 sum |x| < 2^1023): the sum is then RN(S).
std::uint64_t ExponentField(double x)
{
  return (std::bit_cast<std::uint64_t>(x) >> 52) & 0x7FF;
}

bool NoOverflow(std::uint64_t emax, std::size_t n)
{
  return emax + static_cast<std::uint64_t>(std::bit_width(n)) <= 2044;
}

}  // namespace

double FsumPartials(std::span<const double> items)
{
  Partials p;  // the finiteness test inside the loop (MINORS-OWED 109)
  for (std::size_t i = 0; i < items.size(); i++)
  {
    if (!std::isfinite(items[i]))
    {
      return NonFiniteSum(items);
    }
    if (!GrowPartials(p, items[i]))
    {
      // a partial overflows: the file's np.sum fallback, unless an item further on is not
      // finite (then the IEEE answer, as when every item is tested first)
      return AllFinite(items.subspan(i + 1)) ? 0.0 + PairwiseSum(items.data(), items.size())
                                             : NonFiniteSum(items);
    }
  }
  return RoundPartials(p);
}

double Fsum(std::span<const double> items)
{
  Partials p;
  std::uint64_t emax = 0;
  for (const double x : items)
  {
    const std::uint64_t e = ExponentField(x);
    if (e == 0x7FF)
    {
      return FsumPartials(items);  // an item not finite: the IEEE answer as before
    }
    if (x != 0.0)  // a zero leaves the exact sum, so its RN, as it is
    {
      emax = std::max(emax, e);
      if (!GrowPartials(p, x))
      {
        return FsumPartials(items);
      }
    }
  }
  return NoOverflow(emax, items.size()) ? RoundPartials(p) : FsumPartials(items);
}

std::vector<double> CumsumCrPartials(std::span<const double> items)
{
  std::vector<double> out(items.size());
  Partials p;
  bool exact = true;
  for (std::size_t i = 0; exact && i < items.size(); i++)
  {
    exact = std::isfinite(items[i]) && GrowPartials(p, items[i]);
    out[i] = RoundPartials(p);
  }
  if (!exact)
  {
    std::partial_sum(items.begin(), items.end(), out.begin());
  }
  return out;
}

std::vector<double> CumsumCr(std::span<const double> items)
{
  std::vector<double> out(items.size());
  Partials p;
  std::uint64_t emax = 0;
  double prefix = 0.0;  // RN of the empty prefix (no partial): +0.0
  for (std::size_t i = 0; i < items.size(); i++)
  {
    const std::uint64_t e = ExponentField(items[i]);
    if (e == 0x7FF)
    {
      return CumsumCrPartials(items);  // an item not finite: np.cumsum as before
    }
    if (items[i] != 0.0)  // a zero item leaves the exact prefix sum, so its RN, as it was
    {
      emax = std::max(emax, e);
      if (!GrowPartials(p, items[i]))
      {
        return CumsumCrPartials(items);
      }
      prefix = RoundPartials(p);
    }
    out[i] = prefix;
  }
  return NoOverflow(emax, items.size()) ? out : CumsumCrPartials(items);
}

std::vector<double> MatmulCr(std::span<const double> A, std::span<const double> B,
                             std::size_t rows, std::size_t inner, std::size_t cols)
{
  std::vector<double> out(rows * cols), prod(inner);
  for (std::size_t i = 0; i < rows; i++)
  {
    for (std::size_t j = 0; j < cols; j++)
    {
      for (std::size_t k = 0; k < inner; k++)
      {
        prod[k] = A[i * inner + k] * B[k * cols + j];
      }
      out[i * cols + j] = Fsum(prod);
    }
  }
  return out;
}

double MeanCr(std::span<const double> items)
{
  return Fsum(items) / static_cast<double>(items.size());
}

double ScalarSquare(double x)
{
  volatile double two = 2.0;
  return std::pow(x, two);
}

double Cross(double ax, double ay, double bx, double by)
{
  return ax * by - ay * bx;
}

double Dot(double ax, double ay, double bx, double by)
{
  // fsum_np of the two products [r6_i:62-65]: their one addition, a zero +0.0 (round 19i)
  return (ax * bx + ay * by) + 0.0;
}

double ChordNorm(double dx, double dy)
{
  return std::sqrt(dx * dx + dy * dy);
}

double Turning(double ax, double ay, double bx, double by)
{
  return std::atan2(Cross(ax, ay, bx, by), Dot(ax, ay, bx, by));
}

// planar(z) [plane_rule.py]: np.max(z) - np.min(z) through the guard at 'p2:plane'.
bool PlanarChain(const Guard &guard, std::span<const double> xyz)
{
  const std::size_t n = xyz.size() / 3;
  double hi = n ? xyz[2] : 0.0, lo = hi;
  for (std::size_t i = 1; i < n; i++)
  {
    hi = NumpyMaximum(hi, xyz[3 * i + 2]);
    lo = NumpyMinimum(lo, xyz[3 * i + 2]);
  }
  return guard.Cmp(sites_p2::kp2_plane, hi - lo, CmpOp::kLe, 0.0);
}

// layers(z, link) [plane_rule.py]: heights in stable increasing order; a new layer where
// the gap to the previous height is not within link (guarded at 'p2:layer').
std::vector<int> PlaneLayers(const Guard &guard, std::span<const double> z, double link)
{
  std::vector<std::size_t> order(z.size());
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(),
                   [&](std::size_t a, std::size_t b) { return NumpyLess(z[a], z[b]); });
  std::vector<int> layer(z.size(), 0);
  int cur = 0;
  for (std::size_t k = 1; k < order.size(); k++)
  {
    if (!guard.Cmp(sites_p2::kp2_layer, z[order[k]] - z[order[k - 1]], CmpOp::kLe, link))
    {
      cur++;
    }
    layer[order[k]] = cur;
  }
  return layer;
}

// meets(zlo, zhi, lo, hi, link) [plane_rule.py]: per layer the two guarded compares, the
// second read only when the first holds (Python's 'and').
std::vector<int> LayersMet(const Guard &guard, std::span<const double> lo,
                           std::span<const double> hi, double zlo, double zhi, double link)
{
  if (lo.size() != hi.size())
  {
    throw std::invalid_argument(
        "LayersMet: the layers' lower and upper bounds differ in count");
  }
  std::vector<int> met;
  for (std::size_t k = 0; k < lo.size(); k++)
  {
    if (guard.Cmp(sites_p2::kp2_meets_lo, lo[k] - link, CmpOp::kLe, zhi) &&
        guard.Cmp(sites_p2::kp2_meets_hi, hi[k] + link, CmpOp::kGe, zlo))
    {
      met.push_back(int(k));
    }
  }
  return met;
}

// HatSum's weight [r6h:88]: np.where(x <= 1, 2.0 / 3.0 - x ** 2 + 0.5 * x ** 3, np.where(x
// <= 2, (2 - x) ** 3 / 6.0, 0.0)); numpy's x ** 2 is x x, its x ** 3 libm's pow.
double BSplineWeight(double x)
{
  if (x <= 1)
  {
    return 2.0 / 3.0 - x * x + 0.5 * std::pow(x, 3.0);
  }
  return (x <= 2) ? std::pow(2 - x, 3.0) / 6.0 : 0.0;
}

// _bspline_cdf [10ah:1170-1174]: t = np.minimum(|x| / st, 2.0); W = 2 t / 3 - t ** 3 / 3 +
// t ** 4 / 8 on [0, 1], else 11 / 24 + (1 - (2 - t) ** 4) / 24; 0.5 +- W by the sign of x.
double BSplineCdf(double x, double st)
{
  const double t = NumpyMinimum(std::abs(x) / st, 2.0);
  const double W = (t <= 1) ? 2 * t / 3 - std::pow(t, 3.0) / 3 + std::pow(t, 4.0) / 8
                            : 11.0 / 24.0 + (1.0 - std::pow(2.0 - t, 4.0)) / 24.0;
  return (x >= 0) ? 0.5 + W : 0.5 - W;
}

// HatSum.__init__ [r6h:69-75] and _f_hat's unrolling [10ah:152-155]: k = int(np.ceil(3 * h
// / T)) + 1 periods each way on a loop, then np.argsort(kind="stable") (a NaN last).
UnrolledNodes Unroll(std::span<const double> s, double h, bool closed, double T)
{
  const long k = closed ? static_cast<long>(std::ceil(3 * h / T)) + 1 : 0;
  const std::size_t n = s.size();
  std::vector<double> x0;
  std::vector<std::size_t> order;
  for (long j = -k; j <= k; j++)
  {
    for (std::size_t i = 0; i < n; i++)
    {
      x0.push_back(closed ? s[i] + static_cast<double>(j) * T : s[i]);
      order.push_back(order.size());
    }
  }
  std::stable_sort(order.begin(), order.end(),
                   [&](std::size_t a, std::size_t b) { return NumpyLess(x0[a], x0[b]); });
  UnrolledNodes out;
  for (const std::size_t o : order)
  {
    out.node.push_back(o % n);
    out.x.push_back(x0[o]);
  }
  return out;
}

HatSum::HatSum(std::span<const double> s, std::span<const double> a, double h, bool closed,
               double T)
  : st_(h / std::sqrt(2.0))
{
  const UnrolledNodes u = Unroll(s, h, closed, T);
  x_ = u.x;
  for (const std::size_t i : u.node)
  {
    a_.push_back(a[i]);
  }
}

// HatSum.__call__ [r6h:77-92]: per q the nodes in [q - 2 st, q + 2 st], read over the
// widest support's M columns (the masked ones 0.0), summed by the one sum rule, / st.
std::vector<double> HatSum::operator()(std::span<const double> q) const
{
  const std::size_t n = x_.size();
  std::vector<std::size_t> lo(q.size()), hi(q.size());
  std::size_t M = 1;
  for (std::size_t j = 0; j < q.size(); j++)
  {
    lo[j] = std::partition_point(x_.begin(), x_.end(),
                                 [&](double x) { return NumpyLess(x, q[j] - 2 * st_); }) -
            x_.begin();
    hi[j] = std::partition_point(x_.begin(), x_.end(),
                                 [&](double x) { return !NumpyLess(q[j] + 2 * st_, x); }) -
            x_.begin();
    M = std::max(M, hi[j] > lo[j] ? hi[j] - lo[j] : 0);
  }
  std::vector<double> out(q.size(), 0.0), terms(M);
  for (std::size_t j = 0; j < q.size() && n; j++)
  {
    for (std::size_t m = 0; m < M; m++)
    {
      const std::size_t i = std::min(lo[j] + m, n - 1);
      const double w = BSplineWeight(std::abs(q[j] - x_[i]) / st_);
      terms[m] = (lo[j] + m < hi[j]) ? w * a_[i] : 0.0;
    }
    out[j] = Fsum(terms) / st_;
  }
  return out;
}

// _components [r6h:95-115].
std::vector<MaskRun> Components(std::span<const std::uint8_t> mask, bool closed)
{
  const std::size_t n = mask.size();
  const bool any = std::any_of(mask.begin(), mask.end(), [](std::uint8_t m) { return m; });
  if (!any)
  {
    return {};
  }
  if (std::all_of(mask.begin(), mask.end(), [](std::uint8_t m) { return m; }))
  {
    return {MaskRun{0, n - 1, true}};
  }
  std::vector<MaskRun> runs;
  for (std::size_t i = 0; i < n; i++)
  {
    if (mask[i] && (i == 0 || !mask[i - 1]))
    {
      std::size_t j = i;
      while (j + 1 < n && mask[j + 1])
      {
        j++;
      }
      runs.push_back(MaskRun{i, j, false});
    }
  }
  if (closed && runs.size() > 1 && runs.front().i0 == 0 && runs.back().i1 == n - 1)
  {
    runs.front().i0 = runs.back().i0;
    runs.pop_back();
  }
  return runs;
}

// _comps_on [10ah:327-333].
std::vector<GridRun> CompsOn(std::span<const double> g, std::span<const std::uint8_t> mask,
                             double T, bool closed)
{
  std::vector<GridRun> out;
  for (const MaskRun &r : Components(mask, closed))
  {
    const double lo = g[r.i0], hi = g[r.i1] + ((closed && r.i0 > r.i1) ? T : 0.0);
    out.push_back(GridRun{r.i0, r.i1, lo, r.full ? lo + T : hi});
  }
  return out;
}

namespace
{

// Python's min(x, y) of two floats: y only when y < x.
double PyMin(double x, double y)
{
  return (y < x) ? y : x;
}

double PyMax2(double x, double y)
{
  return (y > x) ? y : x;
}

}  // namespace

// _hull_gap [10ah:336-342].
double HullGap(const Guard &guard, double x_lo, double x_hi, double y_lo, double y_hi,
               double T, bool closed)
{
  if (!closed)
  {
    return PyMax2(0.0, PyMax2(x_lo, y_lo) - PyMin(x_hi, y_hi));
  }
  const double d1 = guard.Mod(sites_statement::k10a_261_9, y_lo - x_hi, T);
  const double d2 = guard.Mod(sites_statement::k10a_262_9, x_lo - y_hi, T);
  const bool apart =
      guard.Cmp(sites_statement::k10a_263_36, (x_hi - x_lo) + (y_hi - y_lo), CmpOp::kLt, T);
  return apart ? PyMax2(0.0, PyMin(d1, d2)) : 0.0;
}

namespace
{

// _dist_to's last two lines on the sorted positions x: the nearer of x[k - 1] and x[k] at
// k = np.clip(np.searchsorted(x, q), 1, len(x) - 1) (one position: that one).
std::vector<double> DistToSorted(std::span<const double> q, const std::vector<double> &x)
{
  std::vector<double> out(q.size());
  for (std::size_t j = 0; j < q.size(); j++)
  {
    if (x.size() < 2)
    {
      out[j] = std::abs(q[j] - x[0]);
      continue;
    }
    const std::size_t s = std::partition_point(x.begin(), x.end(), [&](double v)
                                               { return NumpyLess(v, q[j]); }) -
                          x.begin();
    const std::size_t k = std::clamp<std::size_t>(s, 1, x.size() - 1);
    out[j] = NumpyMinimum(std::abs(q[j] - x[k - 1]), std::abs(q[j] - x[k]));
  }
  return out;
}

}  // namespace

// _dist_to [10ah:1237-1244]: pts sorted (np.mod by T on a loop), on a loop with a copy each
// way.
std::vector<double> DistTo(std::span<const double> q, std::span<const double> pts, double T,
                           bool closed)
{
  if (pts.empty())
  {
    return std::vector<double>(q.size(), std::numeric_limits<double>::infinity());
  }
  std::vector<double> p(pts.begin(), pts.end()), x;
  for (double &v : p)
  {
    v = closed ? NumpyMod(v, T) : v;
  }
  std::stable_sort(p.begin(), p.end(), NumpyLess);
  for (const double sh :
       closed ? std::vector<double>{-T, 0.0, T} : std::vector<double>{0.0})
  {
    for (const double v : p)
    {
      x.push_back(sh == 0.0 ? v : v + sh);
    }
  }
  return DistToSorted(q, x);
}

PointWindows::PointWindows(std::span<const double> q)
  : order_(q.size()), sorted_(q.size()),
    finite_(std::all_of(q.begin(), q.end(), [](double x) { return std::isfinite(x); }))
{
  std::iota(order_.begin(), order_.end(), std::size_t{0});
  if (finite_)
  {
    std::stable_sort(order_.begin(), order_.end(),
                     [&q](std::size_t i, std::size_t j) { return q[i] < q[j]; });
  }
  for (std::size_t k = 0; k < q.size(); k++)
  {
    sorted_[k] = q[order_[k]];
  }
}

std::span<const std::size_t> PointWindows::Of(double lo, double hi, double T, bool closed)
{
  const std::size_t n = order_.size();
  if (!finite_ || !(lo <= hi) ||
      (closed && (!(T > 0.0) || n == 0 || sorted_.front() < 0.0 || sorted_.back() > T ||
                  !(hi - lo < T) || !(lo > -T) || !(hi < 2.0 * T))))
  {
    return order_;
  }
  const auto at = [this](double x, bool upper)
  {
    const auto it = upper ? std::upper_bound(sorted_.begin(), sorted_.end(), x)
                          : std::lower_bound(sorted_.begin(), sorted_.end(), x);
    return static_cast<std::size_t>(it - sorted_.begin());
  };
  std::array<std::array<std::size_t, 2>, 3> run{};
  std::size_t runs = 0;
  run[runs++] = {at(lo, false), at(hi, true)};
  if (closed && lo <= 0.0)
  {
    run[runs++] = {at(lo + T, false), n};
  }
  if (closed && hi >= T)
  {
    run[runs++] = {0, at(hi - T, true)};
  }
  std::sort(run.begin(), run.begin() + runs);  // by start: overlapping runs taken once
  out_.clear();
  std::size_t done = 0;
  for (std::size_t r = 0; r < runs; r++)
  {
    for (std::size_t k = std::max(run[r][0], done); k < run[r][1]; k++)
    {
      out_.push_back(order_[k]);
    }
    done = std::max(done, run[r][1]);
  }
  return out_;
}

double WindowMargin(double ee, double g, double T, double a, double b)
{
  const double eps = std::numeric_limits<double>::epsilon();
  return 2.0 * (ee + 1e-6 + 4.0 * g) +
         64.0 * eps * (std::abs(T) + std::abs(a) + std::abs(b) + ee);
}

}  // namespace palace::identv2
