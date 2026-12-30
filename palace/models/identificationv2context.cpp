// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include "models/identificationv2provider.hpp"
#include "models/identificationv2readingpack.hpp"
#include "models/identificationv2sitesprovider.hpp"
#include "models/identificationv2spread.hpp"

// IDENTIFICATION v2, PACKAGE P3 (design note 7.1-7.4, 13.2; rulings P3-R1 (d), P3-R10,
// P3-R11, P3-R12): THE CORNER ROWS, THE GRID PER LAYER, THE CONTEXT / FACING READ AND ITS
// BANDS, THE UNCERTAIN CORNERS, THE OFFSET RULE, ported one for one from the pinned
// provider_r16_h.py ([PRh] = a37b0af06236d983, cited by line), in statement units; every
// discrete decision through P2's guard at its site of the provider group.

namespace palace::identv2
{

namespace
{

namespace S = sites_provider;
constexpr double kR = kRStatementUm;
constexpr double kCellR = 8.0;           // the grid's cell (note 13.2)
constexpr std::size_t kCtxChunk = 2048;  // _ctx_read's chunk of read points [PRh:370]

std::int64_t CellOf(double v)
{
  return static_cast<std::int64_t>(std::floor(v / (kCellR * kR)));
}

}  // namespace

void CornerRows::Append(const CornerRows &rows, std::size_t chain_index)
{
  using Col = std::pair<std::vector<double> *, const std::vector<double> *>;
  for (const Col &c :
       {Col{&x, &rows.x}, Col{&y, &rows.y}, Col{&th, &rows.th}, Col{&convex, &rows.convex},
        Col{&vertex, &rows.vertex}, Col{&s, &rows.s}, Col{&ra, &rows.ra}, Col{&F, &rows.F}})
  {
    c.first->insert(c.first->end(), c.second->begin(), c.second->end());
  }
  chain.insert(chain.end(), rows.Size(), chain_index);
  has_F = rows.has_F;
}

CornerGrid::CornerGrid(const CornerRows &rows) : CornerGrid(rows.x, rows.y) {}

CornerGrid::CornerGrid(std::vector<double> x, std::vector<double> y)
  : x_(std::move(x)), y_(std::move(y))
{
  for (std::size_t i = 0; i < x_.size(); i++)
  {
    cells_[{CellOf(x_[i]), CellOf(y_[i])}].push_back(i);
  }
}

// A row inside the box lies in a cell inside the box's cells (the division by the cell and
// floor are monotone): the cells only prune; the file's four comparisons decide.
std::vector<std::size_t> CornerGrid::Box(double xlo, double ylo, double xhi,
                                         double yhi) const
{
  std::vector<std::size_t> out;
  const auto add = [&](const std::vector<std::size_t> &rows)
  {
    for (std::size_t i : rows)
    {
      if (x_[i] >= xlo && x_[i] <= xhi && y_[i] >= ylo && y_[i] <= yhi)
      {
        out.push_back(i);
      }
    }
  };
  const std::int64_t ia = CellOf(xlo), ib = CellOf(xhi), ja = CellOf(ylo), jb = CellOf(yhi);
  if (ia > ib || ja > jb)
  {
    return out;
  }
  if (static_cast<double>(ib - ia + 1) * static_cast<double>(jb - ja + 1) > cells_.size())
  {
    for (const auto &[key, rows] : cells_)
    {
      if (key.first >= ia && key.first <= ib && key.second >= ja && key.second <= jb)
      {
        add(rows);
      }
    }
  }
  else
  {
    for (std::int64_t i = ia; i <= ib; i++)
    {
      for (std::int64_t j = ja; j <= jb; j++)
      {
        if (const auto it = cells_.find({i, j}); it != cells_.end())
        {
          add(it->second);
        }
      }
    }
  }
  std::sort(out.begin(), out.end());
  return out;
}

CornerRows CtxCorners(const Guard &guard, const ChainReading &reading, const CtxRules &cp,
                      const StatementCalls &calls)
{
  CornerRows out;
  if (reading.atoms.null)
  {
    return out;
  }
  for (const auto &cl : reading.clusters)
  {
    for (const auto &sb : cl.subs)
    {
      const double th = std::abs(sb.theta);
      if ((sb.kind != 'V' && sb.kind != 'F') || !std::isfinite(sb.theta) ||
          guard.Cmp(S::kprov_270_15, th, CmpOp::kLt, cp.min_deg, std::nullopt, 0.0,
                    sb.F_theta))
      {
        continue;
      }
      const double ra =
          sb.kind == 'F' ? RadiusArc(Radians(th), sb.L * kR, calls) / kR : 0.0;
      const auto Fra =
          sb.kind == 'F'  // 19i v2 (F): the radius's coded factor
              ? FRadius(guard, Radians(th), sb.L * kR, sb.F_L, sb.F_theta, calls)
              : std::nullopt;
      if (sb.kind == 'F' &&
          guard.Cmp(S::kprov_273_37, ra, CmpOp::kGt, cp.fillet_max_R + 1e-12,
                    cp.fillet_max_R, 1e-12,
                    Fra ? std::optional<double>(*Fra / kR) : std::nullopt))
      {
        continue;
      }
      const auto X = PosTan(guard, reading, std::span<const double>(&sb.cen, 1)).X;
      const bool convex = guard.Cmp(S::kprov_277_54, sb.theta, CmpOp::kGt, 0.0,
                                    std::nullopt, 0.0, sb.F_theta) == reading.metal_left;
      const bool vertex = sb.kind == 'V' || guard.Cmp(S::kprov_278_52, ra, CmpOp::kEq, 0.0);
      out.x.push_back(X[0]), out.y.push_back(X[1]), out.th.push_back(th);
      out.convex.push_back(convex), out.vertex.push_back(vertex), out.s.push_back(sb.cen);
      // column 7: float(sb.get('F_theta') or 0.0) (a zero or None factor reads 0.0)
      out.ra.push_back(ra),
          out.F.push_back(sb.F_theta && *sb.F_theta != 0.0 ? *sb.F_theta : 0.0);
    }
  }
  return out;
}
namespace
{

// [PRh:939]'s test: the own corner at x inside the member [a, b] (to 1e-9; on a loop also
// x + T), Python's short-circuit 'and' / 'or' kept.
bool OwnCornerOnMember(const Guard &guard, double x, double a, double b, double T,
                       bool closed)
{
  return (guard.Cmp(S::kprov_939_47, x, CmpOp::kGe, a - 1e-9, a, -1e-9) &&
          guard.Cmp(S::kprov_939_47b, x, CmpOp::kLe, b + 1e-9, b, 1e-9)) ||
         (closed && guard.Cmp(S::kprov_939_105, x + T, CmpOp::kGe, a - 1e-9, a, -1e-9) &&
          guard.Cmp(S::kprov_939_105b, x + T, CmpOp::kLe, b + 1e-9, b, 1e-9));
}

// The own corners (their s, in the rows' order) on the member [a, b], appended to sq.
void OwnCornersOnMember(const Guard &guard, std::span<const double> own_s, double a,
                        double b, double T, bool closed, std::vector<double> &sq)
{
  for (const double x : own_s)
  {
    if (OwnCornerOnMember(guard, x, a, b, T, closed))
    {
      sq.push_back(x);
    }
  }
}

// Whether _uncertain_corners reads the members' part [PRh:931] and the seam part
// [PRh:940] of a chain.
bool MembersPartRead(const Guard &guard, const ChainReading &reading)
{
  const auto &at = reading.atoms;
  return !at.null && guard.Cmp(S::kprov_931_28, at.T, CmpOp::kGt, 0.0) &&
         !reading.clusters.empty();
}

bool SeamPartRead(const Guard &guard, const ChainReading &reading)
{
  const auto &at = reading.atoms;
  return !at.null && guard.Cmp(S::kprov_940_29, at.T, CmpOp::kGt, 0.0);
}

// every 0.5 R of the chain's section runs inside S-CONC / S-VTX (a corner may appear)
void SeamCorners(const Guard &guard, const ChainReading &reading,
                 const StatementCalls &calls, std::vector<double> &sq)
{
  const auto q = guard.Arange(S::kprov_941_12, 0.0, reading.atoms.T, 0.5 * kR);
  const auto o = calls.read(guard, reading, q);
  for (std::size_t i = 0; i < q.size(); i++)
  {
    if ((o.mask[i] & (kSeamConc | kSeamVtx)) > 0 && o.code[i] == 0)
    {
      sq.push_back(q[i]);
    }
  }
}

// The uncertain rows at the positions sq of a chain.
CornerRows UncertainRows(const Guard &guard, const ChainReading &reading,
                         const std::vector<double> &sq)
{
  CornerRows out;
  out.has_F = false;  // rows (x, y, 90, convex, a vertex, s): the loosest corner
  const auto X = sq.empty() ? std::vector<double>{} : PosTan(guard, reading, sq).X;
  for (std::size_t i = 0; i < sq.size(); i++)
  {
    out.x.push_back(X[2 * i]), out.y.push_back(X[2 * i + 1]), out.th.push_back(90.0);
    out.convex.push_back(1.0), out.vertex.push_back(1.0), out.s.push_back(sq[i]);
    out.ra.push_back(0.0), out.F.push_back(0.0);
  }
  return out;
}

}  // namespace

CornerRows UncertainCorners(const Guard &guard, const ChainReading &reading,
                            const ProviderMap &map, const CornerRows &own,
                            const StatementCalls &calls)
{
  const auto &at = reading.atoms;
  std::vector<double> sq;
  if (MembersPartRead(guard, reading))
  {
    // zip(pm['members'], pm['risks']): the shorter of the two (a window map has no risks)
    for (std::size_t k = 0; k < std::min(map.members.size(), map.risks.size()); k++)
    {
      if (!map.risks[k].empty())
      {
        OwnCornersOnMember(guard, std::span<const double>(own.s).first(own.Size()),
                           map.unrolled[k].a, map.unrolled[k].b, at.T, at.closed, sq);
      }
    }
  }
  if (SeamPartRead(guard, reading))
  {
    SeamCorners(guard, reading, calls, sq);
  }
  return UncertainRows(guard, reading, sq);
}

namespace
{

// The (member, own corner) tests one item of the members' part carries at most.
constexpr std::size_t kUncertainPairsAnItem = std::size_t(1) << 20;

}  // namespace

std::vector<CornerRows> UncertainCornersSpread(const RootSpread &spread,
                                               std::span<const MapChain> chains,
                                               std::span<const ProviderMap> maps,
                                               std::span<const CornerRows> own)
{
  // A chain's items in the order UncertainCorners appends its positions: the members'
  // part in blocks of members (each with the chain's corner positions), then the seam
  // part (the chain's reading).
  std::vector<std::string> items;
  std::vector<std::size_t> count(chains.size(), 0);
  std::vector<CornerRows> out;
  std::size_t first = 0, bytes = 0;  // the pending call's first chain; its items' bytes
  // The pending call over the ranks (chains first .. end - 1): their rows, in order.
  const auto call = [&](std::size_t end)
  {
    const std::vector<std::string> replies =
        spread.Run(SpreadKind::kUncertainCorners, items);
    for (std::size_t i = first, at = 0; i < end; i++)
    {
      std::vector<double> sq;
      for (std::size_t c = 0; c < count[i]; c++, at++)
      {
        SpreadReader in{replies[at]};
        const std::vector<double> part = in.Vector<double>();
        sq.insert(sq.end(), part.begin(), part.end());
      }
      out.push_back(UncertainRows(*chains[i].guard, *chains[i].reading, sq));
    }
    items.clear(), first = end, bytes = 0;
  };
  for (std::size_t i = 0; i < chains.size(); i++)
  {
    const Guard &guard = *chains[i].guard;
    const ChainReading &reading = *chains[i].reading;
    const std::size_t n = own[i].Size();
    if (MembersPartRead(guard, reading) && n > 0)
    {
      std::vector<double> ab;
      const auto flush = [&]()
      {
        if (!ab.empty())
        {
          SpreadWriter w;
          w.Put<std::uint8_t>(0), w.Put<double>(guard.X()), w.Put<double>(reading.atoms.T);
          w.Put<std::uint8_t>(reading.atoms.closed ? 1 : 0);
          w.PutRange(own[i].s.data(), n), w.PutVector(ab);
          bytes += w.out.size(), items.push_back(std::move(w.out)), count[i]++, ab.clear();
        }
      };
      const std::size_t per = std::max<std::size_t>(1, kUncertainPairsAnItem / n);
      for (std::size_t k = 0; k < std::min(maps[i].members.size(), maps[i].risks.size());
           k++)
      {
        if (!maps[i].risks[k].empty())
        {
          ab.push_back(maps[i].unrolled[k].a), ab.push_back(maps[i].unrolled[k].b);
          if (ab.size() == 2 * per)
          {
            flush();
          }
        }
      }
      flush();
    }
    if (SeamPartRead(guard, reading))
    {
      SpreadWriter w;
      w.Put<std::uint8_t>(1), w.Put<double>(guard.X());
      PackChainReading(w, reading);
      bytes += w.out.size(), items.push_back(std::move(w.out)), count[i]++;
    }
    if (bytes >= kSpreadCallBytes || i + 1 == chains.size())
    {
      call(i + 1);
    }
  }
  return out;
}

std::string UncertainCornersKernel(std::string_view item)
{
  SpreadReader in{item};
  const auto part = in.Get<std::uint8_t>();
  const Guard guard(in.Get<double>());
  std::vector<double> sq;
  if (part == 0)
  {
    const double T = in.Get<double>();
    const bool closed = in.Get<std::uint8_t>() != 0;
    const std::vector<double> own_s = in.Vector<double>(), ab = in.Vector<double>();
    for (std::size_t k = 0; k + 1 < ab.size(); k += 2)
    {
      OwnCornersOnMember(guard, own_s, ab[k], ab[k + 1], T, closed, sq);
    }
  }
  else
  {
    const ChainReading reading = UnpackChainReading(in);
    SeamCorners(guard, reading, ProviderStageCalls(), sq);
  }
  SpreadWriter w;
  w.PutVector(sq);
  return std::move(w.out);
}

LayerCorners LayerCornersOf(std::span<const CornerRows> ctx,
                            std::span<const CornerRows> unc)
{
  CornerRows c, u;
  for (std::size_t i = 0; i < ctx.size(); i++)
  {
    c.Append(ctx[i], i);
  }
  for (std::size_t i = 0; i < unc.size(); i++)
  {
    u.Append(unc[i], i);
  }
  c.has_F = true, u.has_F = false;
  return LayerCorners{std::move(c), std::move(u)};
}

// A hit [PRh:344] needs g_min < g <= G[-1] and |u| <= reach(g), the larger reach of the two
// gaps around g (0 beyond G[-1]); every read of read() moves a gap or a reach by at most
// +kCtxEdgeR. So |D| = hypot(g, u) of a hit is at most the largest over the gaps k of
// hypot(G_k + t, max(reach_k-1, reach_k) + t): 16.89 R for CTX13 (g 16.05 R, reach 5.25 R).
double CtxHitBound(const CtxRules &cp)
{
  double out = 0.0;
  for (std::size_t k = 0; k < cp.gaps_R.size(); k++)
  {
    const double reach = std::max(cp.reach_R[k > 0 ? k - 1 : 0], cp.reach_R[k]) + kCtxEdgeR;
    out = std::max(out, std::hypot(cp.gaps_R[k] + kCtxEdgeR, reach));
  }
  return out * kR;
}

// The prune keeps every row within CtxPruneRadius of the point on each coordinate (a
// superset of the disc), so every pruned row lies more than the margin beyond any hit: no
// guard (widths ~1e-8 um; the tests assert 100 x the largest below the margin) reaches it.
double CtxPruneRadius(const CtxRules &cp)
{
  return CtxHitBound(cp) + kCtxPruneMarginR * kR;
}

namespace
{

// _chord_dev's node turnings [PRh:108-115]: at the end node of each chord (a loop's chords
// include the closing one) |angle(exp(1j (a_k+1 - a_k)))| (= |atan2(sin, cos)| of glibc, as
// numpy computes it: bin/c4/probe_angle.py), an open chain's last 0; and the end node's
// factor Fi + Fo (_fn; none without F_io).
void ChordTurnings(const ReadingAtoms &at, std::vector<double> &tn,
                   std::optional<std::vector<double>> &Fe)
{
  const std::size_t n = at.P.size() / 2, m = at.closed ? n : (n > 0 ? n - 1 : 0);
  std::vector<double> a(m);
  for (std::size_t k = 0; k < m; k++)
  {
    const std::size_t j = (k + 1) % n;
    a[k] = std::atan2(at.P[2 * j + 1] - at.P[2 * k + 1], at.P[2 * j] - at.P[2 * k]);
  }
  tn.assign(m, 0.0);
  for (std::size_t k = 0; k < m; k++)
  {
    const double d = a[(k + 1) % m] - a[k];
    tn[k] = std::abs(std::atan2(std::sin(d), std::cos(d)));
  }
  if (!at.closed && m > 0)
  {
    tn[m - 1] = 0.0;
  }
  if (!at.Fi.empty())
  {
    Fe.emplace(m);
    for (std::size_t k = 0; k < m; k++)
    {
      const std::size_t j = at.closed ? (k + 1) % n : k + 1;
      (*Fe)[k] = at.Fi[j] + at.Fo[j];
    }
  }
}

}  // namespace

std::pair<std::vector<double>, std::optional<std::vector<double>>>
ChordDev(const Guard &guard, const ChainReading &reading, std::span<const double> q)
{
  const auto &at = reading.atoms;
  std::vector<double> tn, d(q.size(), 0.0), se(at.s), qq(q.begin(), q.end());
  std::optional<std::vector<double>> Fe, Fd;
  ChordTurnings(at, tn, Fe);
  CmpExtra x;
  x.F = Fe ? std::optional<Operand>(Operand(*Fe)) : std::nullopt;
  const auto smooth =
      guard.Cmp(S::kprov_103_18, tn, CmpOp::kLt, Radians(reading.p.phi_vertex), x);
  const std::size_t m = tn.size();
  for (std::size_t k = 0; k < m; k++)
  {
    tn[k] = smooth[k] ? tn[k] : 0.0;
  }
  // the turning (and factor) at the start node of chord k: roll(v, 1) on a loop, else
  // np.r_[0.0, v[:-1]]
  const auto start = [&](const std::vector<double> &v, std::size_t k)
  { return at.closed ? v[(k + m - 1) % m] : (k > 0 ? v[k - 1] : 0.0); };
  if (at.closed)
  {
    se.push_back(at.T);
  }
  for (auto &v : qq)
  {
    v = at.closed ? NumpyMod(v, at.T) : (v < 0.0 ? 0.0 : (v > at.T ? at.T : v));  // np.clip
  }
  const auto idx = guard.SearchSorted(S::kprov_106_16, se, qq, SearchSide::kRight);
  if (Fe)
  {
    Fd.emplace(q.size());
  }
  for (std::size_t i = 0; i < q.size() && m > 0; i++)
  {
    const auto k = static_cast<std::size_t>(std::clamp<std::ptrdiff_t>(
        static_cast<std::ptrdiff_t>(idx[i]) - 1, 0, static_cast<std::ptrdiff_t>(m) - 1));
    d[i] = NumpyMaximum(tn[k], start(tn, k));
    if (Fe)
    {
      (*Fd)[i] = NumpyMaximum((*Fe)[k], start(*Fe, k));
    }
  }
  return {d, Fd};
}

namespace
{

// _reach(g, G, Rr) [PRh:312-318] (sites prov:285:8, 288:20): reach(g) of S-CTX-TAIL (um):
// a measured gap its reach, between two the larger, below the smallest the smallest's,
// beyond the largest measured gap 0.
std::vector<double> Reach(const Guard &guard, const std::vector<double> &g,
                          const std::array<double, 4> &G, const std::array<double, 4> &Rr)
{
  const auto k = guard.SearchSorted(S::kprov_285_8, G, g, SearchSide::kLeft);
  CmpExtra x;
  x.t = G.back(), x.eps = 1e-9;
  const auto beyond = guard.Cmp(S::kprov_288_20, g, CmpOp::kGt, G.back() + 1e-9, x);
  std::vector<double> out(g.size());
  for (std::size_t i = 0; i < g.size(); i++)
  {
    const auto at = [&](std::ptrdiff_t j)
    { return Rr[std::clamp<std::ptrdiff_t>(j, 0, 3)]; };
    const auto ki = static_cast<std::ptrdiff_t>(k[i]);
    out[i] = beyond[i] ? 0.0 : (ki == 0 ? Rr[0] : NumpyMaximum(at(ki - 1), at(ki)));
  }
  return out;
}

// The rows of one read's box (the file's cc after its prune [PRh:360-366]), gathered: their
// layer rows, the columns the read compares and which are the chain's own (s not NaN).
struct BoxRows
{
  std::vector<std::size_t> row;
  std::vector<double> x, y, th, convex, vertex, s, ra, F;
  std::vector<std::uint8_t> own;
  bool has_F = true;
};

// The (point, row) pairs of one chunk: point-major, the rows ascending (positions in the
// box): the order of numpy's (chunk, rows) arrays when every point takes every box row.
struct CtxPairs
{
  std::vector<std::size_t> point, row;
};

// The rows' angle factor _fcc [PRh:307-309]: column 7, none for the uncertain rows.
std::optional<Operand> Fcc(const BoxRows &b)
{
  return b.has_F ? std::optional<Operand>(Operand(b.F)) : std::nullopt;
}

std::vector<double> AbsDiff(const std::vector<double> &v, double c)
{
  std::vector<double> out(v.size());
  std::transform(v.begin(), v.end(), out.begin(),
                 [c](double x) { return std::abs(x - c); });
  return out;
}

// in_facing_domain's class test of one entry [PRi:369-385] (sites prov:300:37, 301:28) on
// the box rows: a vertex within tol + dth of its angle (with dg > 0 a corner of arc radius
// <= 0.5 R reads as a vertex too, R13.G-5 (c)), of the entry's sign; an entry of another
// kind is refused by name (R19I-R31 Q5, list item 28: the kind-F branch prov:303 left).
// Every compare runs over every box row, as numpy's.
std::vector<std::uint8_t> FacingClassOk(const Guard &guard, const BoxRows &b,
                                        const FacingEntry &f, double dg, double dth)
{
  if (f.kind != "V")
  {
    throw TableUnsupported("a facing entry of kind '" + f.kind +
                           "' (field 'kind': only 'V' is served)");
  }
  const std::size_t n = b.row.size();
  std::vector<std::uint8_t> ok(n, 0), r05(n, 0);
  CmpExtra xF, x05;
  xF.F = Fcc(b), x05.t = 0.5, x05.eps = 1e-9;
  if (dg > 0)
  {
    r05 = guard.Cmp(S::kprov_300_37, b.ra, CmpOp::kLe, 0.5 + 1e-9, x05);
  }
  const auto c2 =
      guard.Cmp(S::kprov_301_28, AbsDiff(b.th, f.deg), CmpOp::kLe, f.tol + dth, xF);
  for (std::size_t i = 0; i < n; i++)
  {
    const bool vertex = b.vertex[i] > 0 || r05[i];
    ok[i] = vertex && c2[i] && ((b.convex[i] > 0) == f.convex);
  }
  return ok;
}

// in_facing_domain(cc, g, fac, dg, dth) [PRh:321-336] on the pairs: an entry's class and
// the pair's gap within [g_lo - dg, g_hi + dg] R (sites prov:305:33, 305:73).
std::vector<std::uint8_t> InFacingDomain(const Guard &guard, const BoxRows &b,
                                         const CtxPairs &pr, const std::vector<double> &g,
                                         const std::vector<FacingEntry> &fac, double dg,
                                         double dth)
{
  std::vector<std::uint8_t> ok(g.size(), 0);
  for (const auto &f : fac)
  {
    const auto cls = FacingClassOk(guard, b, f, dg, dth);
    CmpExtra lo, hi;
    lo.t = (f.g_lo - dg) * kR, lo.eps = -1e-9, hi.t = (f.g_hi + dg) * kR, hi.eps = 1e-9;
    const auto a = guard.Cmp(S::kprov_305_33, g, CmpOp::kGe, (f.g_lo - dg) * kR - 1e-9, lo);
    const auto c = guard.Cmp(S::kprov_305_73, g, CmpOp::kLe, (f.g_hi + dg) * kR + 1e-9, hi);
    for (std::size_t p = 0; p < g.size(); p++)
    {
      ok[p] = ok[p] || (cls[pr.row[p]] && a[p] && c[p]);
    }
  }
  return ok;
}

BoxRows GatherBox(const CornerRows &cc, std::vector<std::size_t> rows, std::size_t chain)
{
  BoxRows b;
  b.has_F = cc.has_F;
  for (std::size_t r : rows)
  {
    b.x.push_back(cc.x[r]), b.y.push_back(cc.y[r]), b.th.push_back(cc.th[r]);
    b.convex.push_back(cc.convex[r]), b.vertex.push_back(cc.vertex[r]),
        b.s.push_back(cc.s[r]);
    b.ra.push_back(cc.ra[r]), b.F.push_back(cc.F[r]), b.own.push_back(cc.chain[r] == chain);
  }
  b.row = std::move(rows);
  return b;
}

// The pairs of the points [k0, k1) of a read (X: their positions): every box row at every
// point (kBox, the file's arrays) or the box rows within r of the point on each coordinate
// (kGrid, the product's prune; in_box: a layer row's position in the box, else -1).
CtxPairs ChunkPairs(const CornerGrid &grid, const std::vector<std::ptrdiff_t> &in_box,
                    std::size_t n_box, const std::vector<double> &X, std::size_t k0,
                    std::size_t k1, CtxPrune prune, double r)
{
  CtxPairs pr;
  for (std::size_t i = k0; i < k1; i++)
  {
    const auto near = prune == CtxPrune::kGrid ? grid.Box(X[2 * i] - r, X[2 * i + 1] - r,
                                                          X[2 * i] + r, X[2 * i + 1] + r)
                                               : std::vector<std::size_t>{};
    for (std::size_t j = 0; j < (prune == CtxPrune::kGrid ? near.size() : n_box); j++)
    {
      const std::ptrdiff_t b =
          prune == CtxPrune::kGrid ? in_box[near[j]] : std::ptrdiff_t(j);
      if (b >= 0)
      {
        pr.point.push_back(i - k0), pr.row.push_back(static_cast<std::size_t>(b));
      }
    }
  }
  return pr;
}

// One read's values its chunks compare with: cp's gaps G and reaches Rr (um), g_min and
// own_far (um), the loop, whether the box holds an own row, meas per box row, the domain.
struct ReadState
{
  std::array<double, 4> G, Rr;
  double g_min, own_far, T;
  bool closed, any_own;
  std::vector<std::uint8_t> meas;
  const std::vector<FacingEntry> *fac;
  double dg, dth;
};

// The pairs' gap g along the metal-side normal and u along the tangent (D = the row minus
// the point; numpy's einsum 'ijk,ik->ij' = the plain d0 n0 + d1 n1:
// bin/c4/probe_einsum.py).
void PairGapsAlong(const BoxRows &b, const CtxPairs &pr, const std::vector<double> &X,
                   const std::vector<double> &t, const std::vector<double> &nrm,
                   std::size_t k0, std::vector<double> &g, std::vector<double> &u)
{
  g.resize(pr.row.size()), u.resize(pr.row.size());
  for (std::size_t p = 0; p < pr.row.size(); p++)
  {
    const std::size_t i = 2 * (k0 + pr.point[p]), r = pr.row[p];
    const double d0 = b.x[r] - X[i], d1 = b.y[r] - X[i + 1];
    g[p] = d0 * nrm[i] + d1 * nrm[i + 1], u[p] = d0 * t[i] + d1 * t[i + 1];
  }
}

// A hit [PRh:374-379] (sites prov:344:15, 344:41, 344:63 with _reach twice, as Python
// evaluates its arguments): g beyond g_min, within the largest gap, |u| within reach(g).
std::vector<std::uint8_t> ChunkHits(const Guard &guard, const ReadState &st,
                                    const std::vector<double> &g,
                                    const std::vector<double> &u)
{
  CmpExtra xg, xu;
  xg.t = st.G[3], xg.eps = 1e-9;
  auto hit = guard.Cmp(S::kprov_344_15, g, CmpOp::kGt, st.g_min);
  const auto h2 = guard.Cmp(S::kprov_344_41, g, CmpOp::kLe, st.G[3] + 1e-9, xg);
  std::vector<double> au = AbsDiff(u, 0.0), rb = Reach(guard, g, st.G, st.Rr);
  std::transform(rb.begin(), rb.end(), rb.begin(), [](double x) { return x + 1e-12; });
  const auto rt = Reach(guard, g, st.G, st.Rr);
  xu.t = Operand(rt), xu.eps = 1e-12;
  const auto h3 = guard.Cmp(S::kprov_344_63, au, CmpOp::kLe, rb, xu);
  for (std::size_t p = 0; p < hit.size(); p++)
  {
    hit[p] = hit[p] && h2[p] && h3[p];
  }
  return hit;
}

// An own corner flags only farther than own_far along the chain [PRh:376-379] (site
// prov:349:28 over the own rows' pairs whenever the box holds an own row; a loop the
// shorter way round).
void OwnFar(const Guard &guard, const ReadState &st, const BoxRows &b, const CtxPairs &pr,
            std::span<const double> qs, std::vector<std::uint8_t> &hit)
{
  if (!st.any_own)
  {
    return;
  }
  std::vector<std::size_t> at;
  std::vector<double> ds;
  for (std::size_t p = 0; p < pr.row.size(); p++)
  {
    if (b.own[pr.row[p]])
    {
      const double d = std::abs(qs[pr.point[p]] - b.s[pr.row[p]]);
      ds.push_back(st.closed ? NumpyMinimum(d, st.T - d) : d), at.push_back(p);
    }
  }
  const auto far = guard.Cmp(S::kprov_349_28, ds, CmpOp::kGt, st.own_far);
  for (std::size_t j = 0; j < at.size(); j++)
  {
    hit[at[j]] = hit[at[j]] && far[j];
  }
}

// The chunk's flags per point [PRh:380-386] (site prov:351:39, then in_facing_domain's):
// the flag = any hit; its class UNMEASURED unless every hit is a measured corner at g >=
// G[0]; dom = every hit inside the facing domain.
void ChunkFlags(const Guard &guard, const ReadState &st, const BoxRows &b,
                const CtxPairs &pr, const std::vector<double> &g,
                const std::vector<std::uint8_t> &hit, std::span<const std::size_t> sel,
                std::size_t k0, CtxFlags &out)
{
  CmpExtra x0;
  x0.t = st.G[0], x0.eps = -1e-9;
  const auto g0 = guard.Cmp(S::kprov_351_39, g, CmpOp::kGe, st.G[0] - 1e-9, x0);
  const auto inside = InFacingDomain(guard, b, pr, g, *st.fac, st.dg, st.dth);
  const std::size_t n = std::min<std::size_t>(sel.size() - k0, kCtxChunk);
  std::vector<std::uint8_t> h(n, 0), um(n, 0), outside(n, 0);
  for (std::size_t p = 0; p < hit.size(); p++)
  {
    const std::size_t i = pr.point[p];
    h[i] |= hit[p], um[i] |= hit[p] && !(st.meas[pr.row[p]] && g0[p]);
    outside[i] |= hit[p] && !inside[p];
  }
  for (std::size_t i = 0; i < n; i++)
  {
    const std::size_t j = sel[k0 + i];
    out.ctx[j] = h[i], out.dom[j] = h[i] && !outside[i];
    out.cls[j] = h[i] ? (um[i] ? "UNMEASURED" : "CTX") : "";
  }
}

// The read's own tangent, turned by drot (rad, per point) [PRh:355-358], and the normal to
// the metal side [PRh:359].
void TurnedFrame(std::vector<double> &t, std::span<const double> drot,
                 std::span<const std::size_t> sel, bool metal_left,
                 std::vector<double> &nrm)
{
  nrm.resize(t.size());
  for (std::size_t k = 0; k < sel.size(); k++)
  {
    if (!drot.empty())
    {
      const double c = std::cos(drot[sel[k]]), s = std::sin(drot[sel[k]]);
      const double t0 = t[2 * k], t1 = t[2 * k + 1];
      t[2 * k] = c * t0 - s * t1, t[2 * k + 1] = s * t0 + c * t1;
    }
    const double sg = metal_left ? 1.0 : -1.0;
    nrm[2 * k] = sg * t[2 * k + 1], nrm[2 * k + 1] = sg * -t[2 * k];
  }
}

}  // namespace

CtxFlags CtxRead(const Guard &guard, const ChainReading &reading,
                 const ChainContext &context, bool unc, std::span<const double> q,
                 std::span<const std::int8_t> code, const std::vector<FacingEntry> &fac,
                 const CtxRules &cp, double dg, double dth, std::span<const double> drot)
{
  const std::size_t n = q.size();
  CtxFlags out{std::vector<std::uint8_t>(n, 0), std::vector<std::uint8_t>(n, 0),
               std::vector<std::string>(n)};
  const LayerCorners *layer = context.layer;
  const CornerRows *cc = layer ? (unc ? &layer->unc : &layer->ctx) : nullptr;
  std::vector<std::size_t> sel;  // the section points (code 0)
  std::vector<double> qs;
  for (std::size_t i = 0; cc && cc->Size() > 0 && i < n; i++)
  {
    if (code[i] == 0)
    {
      sel.push_back(i), qs.push_back(q[i]);
    }
  }
  if (!cc || cc->Size() == 0 || sel.empty())
  {
    return out;
  }
  auto [X, t] = PosTan(guard, reading, qs);
  std::vector<double> nrm;
  TurnedFrame(t, drot, sel, reading.metal_left, nrm);
  ReadState st{{},
               {},
               cp.g_min_R * kR,
               cp.own_far_R * kR,
               reading.atoms.T,
               reading.atoms.closed,
               false,
               {},
               &fac,
               dg,
               dth};
  for (std::size_t k = 0; k < 4; k++)
  {
    st.G[k] = cp.gaps_R[k] * kR, st.Rr[k] = cp.reach_R[k] * kR;
  }
  // the file's unguarded prune: the box of the points +- (G[-1] + max reach) [PRh:360-361]
  const double far = st.G[3] + std::max({st.Rr[0], st.Rr[1], st.Rr[2], st.Rr[3]});
  double lo[2] = {X[0], X[1]}, hi[2] = {X[0], X[1]};
  for (std::size_t k = 0; k < qs.size(); k++)
  {
    for (int c = 0; c < 2; c++)
    {
      lo[c] = NumpyMinimum(lo[c], X[2 * k + c]), hi[c] = NumpyMaximum(hi[c], X[2 * k + c]);
    }
  }
  const auto &grid = unc ? layer->unc_grid : layer->ctx_grid;
  const BoxRows b = GatherBox(
      *cc, grid.Box(lo[0] - far, lo[1] - far, hi[0] + far, hi[1] + far), context.chain);
  if (b.row.empty())
  {
    return out;
  }
  CmpExtra xm;
  xm.F = Fcc(b);
  st.meas = guard.Cmp(S::kprov_336_12, AbsDiff(b.th, cp.meas_deg), CmpOp::kLe,
                      cp.meas_tol_deg, xm);
  for (std::size_t r = 0; r < b.row.size(); r++)
  {
    st.meas[r] = st.meas[r] && b.convex[r] > 0 && b.vertex[r] > 0;
  }
  st.any_own = std::any_of(b.own.begin(), b.own.end(), [](std::uint8_t o) { return o; });
  std::vector<std::ptrdiff_t> in_box(context.prune == CtxPrune::kGrid ? cc->Size() : 0, -1);
  for (std::size_t r = 0; !in_box.empty() && r < b.row.size(); r++)
  {
    in_box[b.row[r]] = static_cast<std::ptrdiff_t>(r);
  }
  const double radius = CtxPruneRadius(cp);
  std::vector<double> g, u;
  for (std::size_t k0 = 0; k0 < sel.size(); k0 += kCtxChunk)
  {
    const auto pr = ChunkPairs(grid, in_box, b.row.size(), X, k0,
                               std::min(k0 + kCtxChunk, sel.size()), context.prune, radius);
    PairGapsAlong(b, pr, X, t, nrm, k0, g, u);
    auto hit = ChunkHits(guard, st, g, u);
    OwnFar(guard, st, b, pr, std::span<const double>(qs).subspan(k0), hit);
    ChunkFlags(guard, st, b, pr, g, hit, sel, k0, out);
  }
  return out;
}

namespace
{

// CTX13 with its gaps moved by dg, its reaches by dr, g_min by dmin and own_far by dfar
// (R), as read() writes its variants (dict(cp, gaps_R=tuple(x + dg ...), ...))
// [PRh:858-877].
CtxRules Moved(const CtxRules &cp, double dg, double dr, double dmin, double dfar)
{
  CtxRules c = cp;
  for (std::size_t k = 0; k < c.gaps_R.size(); k++)
  {
    c.gaps_R[k] = cp.gaps_R[k] + dg, c.reach_R[k] = cp.reach_R[k] + dr;
  }
  c.g_min_R = cp.g_min_R + dmin, c.own_far_R = cp.own_far_R + dfar;
  return c;
}

}  // namespace

ContextReading ReadContext(const Guard &guard, const ChainReading &reading,
                           const ChainContext &context, std::span<const double> q,
                           std::span<const std::int8_t> code,
                           std::vector<std::int8_t> &prov)
{
  const auto &fac = (context.table ? *context.table : StatementArmTable()).facing;
  const CtxRules cp;
  const double t = kCtxEdgeR;
  const auto read = [&](bool unc, const CtxRules &c, double dg = 0.0, double dth = 0.0,
                        std::span<const double> drot = {})
  { return CtxRead(guard, reading, context, unc, q, code, fac, c, dg, dth, drot); };
  ContextReading out{read(false, cp), std::vector<std::uint8_t>(q.size(), 0)};
  const CtxFlags &m = out.main;
  if (!kContextRemedy)
  {
    return out;
  }
  for (std::size_t i = 0; i < q.size(); i++)
  {
    prov[i] = (m.ctx[i] && m.dom[i] && prov[i] == 0) ? 3 : prov[i];
  }
  std::vector<std::vector<std::uint8_t>> fl;  // the reads of the provision
  for (double dg : {-t, t})
  {
    for (double dr : {-t, t})
    {
      fl.push_back(read(false, Moved(cp, dg, dr, dg, -dr)).dom);
    }
  }
  // R14.E-2: the own tangent turned by -+ the larger smooth node turning at the chord's
  // ends
  const auto [dlt, Fdlt] = ChordDev(guard, reading, q);
  CmpExtra xd;
  xd.F = Fdlt ? std::optional<Operand>(Operand(*Fdlt)) : std::nullopt;
  const auto turned = guard.Cmp(S::kprov_835_18, dlt, CmpOp::kGt, 0.0, xd);
  if (std::any_of(turned.begin(), turned.end(), [](std::uint8_t x) { return x; }))
  {
    for (double sg : {-1.0, 1.0})
    {
      std::vector<double> drot(dlt);
      std::transform(drot.begin(), drot.end(), drot.begin(),
                     [sg](double x) { return sg * x; });
      fl.push_back(read(false, cp, 0.0, 0.0, drot).dom);
    }
  }
  fl.push_back(m.dom);
  for (std::size_t i = 0; i < q.size(); i++)
  {
    const bool any = std::any_of(fl.begin(), fl.end(), [i](const auto &f) { return f[i]; });
    const bool all = std::all_of(fl.begin(), fl.end(), [i](const auto &f) { return f[i]; });
    out.unst[i] = any && !all;
  }
  // R12.A-6 (e): where a facing corner may change, the uncertain corners read loosely
  for (double dg : (context.layer && context.layer->unc.Size() > 0)
                       ? std::vector<double>{-t, t}
                       : std::vector<double>{})
  {
    const auto d = read(true, Moved(cp, dg, t, -t, -t), t).dom;
    std::transform(d.begin(), d.end(), out.unst.begin(), out.unst.begin(),
                   [](std::uint8_t a, std::uint8_t b) { return std::uint8_t(a || b); });
  }
  // R13.E: the domain's edge, its gap bounds moved by -+ t and its angles by -+
  // arm_band_deg
  for (const auto &[dg, dth] : {std::pair{-t, -kArmBandDeg}, std::pair{t, kArmBandDeg}})
  {
    const auto dv = read(false, cp, dg, dth).dom;
    for (std::size_t i = 0; i < q.size(); i++)
    {
      out.unst[i] = out.unst[i] || (m.ctx[i] && dv[i] != m.dom[i]);
    }
  }
  return out;
}

// THE OFFSET RULE (design note 7.4, 13.1 (ii), 13.2; ruling P3-R12).
// A row passes only if g <= g_max (prov:998:19) and d <= sqrt 2 g + foot + 0.25 R
// (prov:1002:19), so its distance d to the sub-cluster's centre is at most sqrt 2 g_max +
// foot + 0.25 R (24.59 R today), up to the guard widths there (~1e-8 um): the product's
// candidates (the rows within OffsetCandidateRadius on each coordinate, a superset of that
// disc) hold every row that can pass; the file compares every other chain's row.
double OffsetPassBound(const OffsetRules &op)
{
  return std::sqrt(2.0) * (op.g_max_R * kR) + op.foot_R * kR + 0.25 * kR;
}

double OffsetCandidateRadius(const OffsetRules &op)
{
  return OffsetPassBound(op) + kOffsetPruneMarginR * kR;
}

std::pair<double, std::string> OffsetReach(const Guard &guard, double g_R, bool convex,
                                           const OffsetRules &op)
{
  const auto &G = op.gaps_R;
  const auto &Rr = convex ? op.reach_conv_R : op.reach_conc_R;
  if (guard.Cmp(S::kprov_966_7, g_R, CmpOp::kGt, G.back() + 0.25))
  {
    return {*std::max_element(Rr.begin(), Rr.end()) * kR, "OFFSET-UNMEASURED"};
  }
  const auto k = guard.SearchSorted(S::kprov_968_12, G, g_R - 1e-9, SearchSide::kLeft)[0];
  const double r = k == 0 ? Rr[0] : PyMax(Rr[std::min(k, G.size() - 1)], Rr[k - 1]);
  return {r * kR, "OFFSET"};
}

OffsetSamples OffsetSamplesOf(const Guard &guard, const ChainReading &reading)
{
  auto q = guard.Arange(S::kprov_986_8, 0.0, reading.atoms.T, 0.1 * kR);
  const auto X = PosTan(guard, reading, q).X;
  std::vector<double> x(q.size()), y(q.size());
  for (std::size_t i = 0; i < q.size(); i++)
  {
    x[i] = X[2 * i], y[i] = X[2 * i + 1];
  }
  CornerGrid grid(x, y);
  return {std::move(q), std::move(x), std::move(y), std::move(grid)};
}

double OffsetGapAll(const OffsetSamples &s, double x, double y)
{
  if (s.q.empty())
  {
    throw std::invalid_argument("identification v2: offset_intervals' np.min of no sample");
  }
  double g = std::hypot(s.x[0] - x, s.y[0] - y);
  for (std::size_t i = 1; i < s.q.size(); i++)
  {
    g = std::min(g, std::hypot(s.x[i] - x, s.y[i] - y));  // np.minimum's fold (no NaN)
  }
  return g;
}

// THE SAMPLE INDEX'S BOUND (ruling P3-R12 (b)): B = the distance of one sample j (the one
// nearest c) bounds the minimum g <= B. A sample i holds the minimum only if its distance
// h_i <= B; glibc's hypot is within one ulp of the exact value, which is at least the
// larger of |dx_i|, |dy_i|, so then |dx_i| and |dy_i| <= B (1 + 2^-51). The grid returns
// every sample within B + slack of the row on each coordinate (the slack, 1e-9 x (1 + |x|
// + |y| + B), covers that factor and the rounding of dx_i and of the box's bounds by many
// orders): every sample it skips is farther than B, none holds the minimum, and the
// minimum over the rest (j included) is the file's minimum bit for bit.
double OffsetGap(const OffsetSamples &s, double x, double y, double c)
{
  if (s.q.empty())
  {
    throw std::invalid_argument("identification v2: offset_intervals' np.min of no sample");
  }
  const auto it = std::lower_bound(s.q.begin(), s.q.end(), c);
  const auto j = std::min<std::size_t>(it - s.q.begin(), s.q.size() - 1);
  const double B = std::hypot(s.x[j] - x, s.y[j] - y);
  const double e = B + 1e-9 * (1.0 + std::abs(x) + std::abs(y) + B);
  double g = B;
  for (std::size_t i : s.grid.Box(x - e, y - e, x + e, y + e))
  {
    g = std::min(g, std::hypot(s.x[i] - x, s.y[i] - y));
  }
  return g;
}

namespace
{

// One own V / F sub-cluster of the offset read: its centre's arclength c (modulo a loop),
// position (xc, yc) and side.
struct OffsetSub
{
  const SubCluster *sb;
  double c, xc, yc;
  bool convex;
};

// The candidate rows of one sub-cluster (ruling P3-R12 (1)): kBox every other chain's row
// (fc, the file's); kGrid those within the radius of its centre on each coordinate.
std::vector<std::size_t> OffsetCandidates(const ChainContext &context,
                                          const std::vector<std::size_t> &fc,
                                          const OffsetSub &u, double radius)
{
  if (context.prune == CtxPrune::kBox)
  {
    return fc;
  }
  std::vector<std::size_t> out;
  for (std::size_t i : context.layer->ctx_grid.Box(u.xc - radius, u.yc - radius,
                                                   u.xc + radius, u.yc + radius))
  {
    if (context.layer->ctx.chain[i] != context.chain)
    {
      out.push_back(i);
    }
  }
  return out;
}

// One (sub-cluster, row) pair [PRh:1031-1043]: g (once per row: gap), the distance to the
// centre d against sqrt 2 g + foot (+ 0.25 R), the reach and class at g, the band; two
// intervals out from the hull ends when the row is an offset corner or banded.
void OffsetPair(const Guard &guard, const OffsetSamples &s, const CornerRows &cc,
                std::size_t row, const OffsetSub &u, const OffsetRules &op,
                std::vector<double> &gap, std::vector<OffsetInterval> &out)
{
  if (std::isnan(gap[row]))
  {
    gap[row] = OffsetGap(s, cc.x[row], cc.y[row], u.c);
  }
  const double g = gap[row];
  if (guard.Cmp(S::kprov_998_19, g, CmpOp::kGt, op.g_max_R * kR))
  {
    return;
  }
  const double d = std::hypot(cc.x[row] - u.xc, cc.y[row] - u.yc);
  const double thr = std::sqrt(2.0) * g + op.foot_R * kR;
  if (guard.Cmp(S::kprov_1002_19, d, CmpOp::kGt, thr + 0.25 * kR))
  {
    return;
  }
  const auto [reach, cls] = OffsetReach(guard, g / kR, u.convex, op);
  const bool band = guard.Cmp(S::kprov_1005_23, std::abs(d - thr), CmpOp::kLe, 0.25 * kR);
  // None ('') when not an offset corner here but within 0.25 R of being one: banded only
  const std::string c_ = guard.Cmp(S::kprov_1006_29, d, CmpOp::kLe, thr) ? cls : "";
  if (guard.Cmp(S::kprov_1007_19, d, CmpOp::kLe, thr) || band)
  {
    const SubCluster &sb = *u.sb;
    out.push_back({sb.b, sb.b + reach, c_, band, sb.b + reach});
    out.push_back({sb.a - reach, sb.a, c_, band, sb.a - reach});
  }
}

}  // namespace

std::vector<OffsetInterval> OffsetIntervals(const Guard &guard, const ChainReading &reading,
                                            const ChainContext &context,
                                            const OffsetRules &op)
{
  const auto &at = reading.atoms;
  if (at.null || !guard.Cmp(S::kprov_978_28, at.T, CmpOp::kGt, 0.0) ||
      reading.clusters.empty() || !context.layer)
  {
    return {};
  }
  const CornerRows &cc = context.layer->ctx;
  std::vector<std::size_t> fc;  // the other chains' rows (the file's s NaN), in layer order
  for (std::size_t i = 0; i < cc.Size(); i++)
  {
    if (cc.chain[i] != context.chain)
    {
      fc.push_back(i);
    }
  }
  if (fc.empty())
  {
    return {};
  }
  const double T = at.T, radius = OffsetCandidateRadius(op);
  const auto s = OffsetSamplesOf(guard, reading);
  std::vector<double> gap(cc.Size(), std::numeric_limits<double>::quiet_NaN());
  std::vector<OffsetInterval> out;
  for (const auto &cl : reading.clusters)
  {
    for (const auto &sb : cl.subs)
    {
      if ((sb.kind != 'V' && sb.kind != 'F') ||
          guard.Cmp(S::kprov_991_47, std::abs(sb.theta), CmpOp::kLt, 20.0, std::nullopt,
                    0.0, sb.F_theta))
      {
        continue;
      }
      const double c = at.closed ? NumpyMod(sb.cen, T) : sb.cen;
      const auto Xc = PosTan(guard, reading, std::span<const double>(&c, 1)).X;
      const OffsetSub u{&sb, c, Xc[0], Xc[1],
                        guard.Cmp(S::kprov_995_22, sb.theta, CmpOp::kGt, 0.0, std::nullopt,
                                  0.0, sb.F_theta) == reading.metal_left};
      for (std::size_t row : OffsetCandidates(context, fc, u, radius))
      {
        OffsetPair(guard, s, cc, row, u, op, gap, out);
      }
    }
  }
  return out;
}

}  // namespace palace::identv2
