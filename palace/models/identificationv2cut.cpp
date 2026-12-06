// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2split.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>
#include "models/identificationv2geometry.hpp"

namespace palace::identv2::split
{

//
// PACKAGE P5's SECOND ARRAY UNIT (design note version 5, 2.1): X5 and the corner cut, the
// gather by sheet and device conductor, OWN, W1 by area, JGAP, LEAVES-DEVICE with the outer
// faces' class, the T5 raw owners and THE ONE OWNER LIST with its one conversion. Standard
// library only; compiled with -ffp-contract=off (no fused multiply-add, 12.1).
//

std::vector<double> KeptArclength(const SplitChain &chain)
{
  const std::size_t n = chain.x.size();
  std::vector<double> xi(chain.loop ? n + 1 : n, 0.0);
  for (std::size_t k = 1; k < xi.size(); k++)
  {
    const Point3 &a = chain.x[k - 1], &b = chain.x[k % n];
    const double dx = b[0] - a[0], dy = b[1] - a[1], dz = b[2] - a[2];
    xi[k] = xi[k - 1] + std::sqrt(dx * dx + dy * dy + dz * dz);
  }
  return xi;
}

double KeptOfReading(const SplitChain &chain, const std::vector<double> &xi, double t)
{
  const std::vector<double> &q = chain.q;
  if (q.size() != xi.size() || q.size() < 2)
  {
    throw std::invalid_argument("KeptOfReading: the reading and kept arclengths differ");
  }
  const double L = q.back();
  if (chain.loop ? (t < -L || t >= 2.0 * L) : (t < 0.0 || t > L))
  {
    throw std::invalid_argument("KeptOfReading: t outside the chain");
  }
  if (chain.loop)
  {
    t = (t < 0.0) ? t + L : ((t >= L) ? t - L : t);
  }
  const auto it = std::upper_bound(q.begin(), q.end(), t);
  std::size_t k = (it == q.begin()) ? 0 : static_cast<std::size_t>(it - q.begin()) - 1;
  if (q[k] == t)
  {
    return xi[k];
  }
  k = std::min(k, q.size() - 2);
  return xi[k] + (t - q[k]) * (xi[k + 1] - xi[k]) / (q[k + 1] - q[k]);
}

namespace
{

// The claims of chain ch: the range [first, last) of ClaimSet ids (sorted by (chain,
// t0_k)).
std::pair<std::size_t, std::size_t> ClaimRange(const ClaimSet &claims, std::int32_t ch)
{
  const auto lo = std::lower_bound(claims.chain.begin(), claims.chain.end(), ch);
  const auto hi = std::upper_bound(lo, claims.chain.end(), ch);
  return {static_cast<std::size_t>(lo - claims.chain.begin()),
          static_cast<std::size_t>(hi - claims.chain.begin())};
}

}  // namespace

std::int8_t SpansReason(const std::vector<SplitPiece> &spans, const ClaimSet &claims,
                        const std::vector<SplitChain> &chains, double tau_id,
                        std::vector<std::int32_t> *held)
{
  std::map<std::int32_t, double> cover;  // per claim met: the length the spans cover of it
  for (const SplitPiece &s : spans)
  {
    const SplitChain &chain = chains[s.chain];
    const double L = chain.q.back();
    const auto [c0, c1] = ClaimRange(claims, s.chain);
    for (const double k :
         (chain.loop ? std::vector<double>{-1.0, 0.0, 1.0} : std::vector<double>{0.0}))
    {
      for (std::size_t c = c0; c < c1; c++)
      {
        const bool sliver = claims.t1_r[c] - claims.t0_r[c] <= tau_id;
        const double t0 = claims.t0_r[c] + k * L, t1 = claims.t1_r[c] + k * L;
        const double part = std::min(t1, s.hi.t) - std::max(t0, s.lo.t),
                     m = 0.5 * (t0 + t1);
        if (!sliver && part > 0.0)
        {
          cover[static_cast<std::int32_t>(c)] += part;
        }
        else if (sliver && s.lo.t <= m && m < s.hi.t)
        {
          cover[static_cast<std::int32_t>(c)] = std::numeric_limits<double>::infinity();
        }
      }
    }
  }
  std::uint32_t bits = 0;
  std::vector<std::int32_t> met;
  for (const auto &[c, v] : cover)
  {
    if (v > tau_id)
    {
      bits |= claims.reasons[static_cast<std::size_t>(c)];
      met.push_back(c);
    }
  }
  if (held != nullptr)
  {
    *held = std::move(met);
  }
  return bits == 0 ? std::int8_t(-1) : static_cast<std::int8_t>(std::countr_zero(bits));
}

std::vector<SplitPiece> CornerMemberPieces(const SplitOutcome &split, std::size_t i)
{
  std::vector<SplitPiece> pieces;
  const auto &strs = split.stretches.stretches;
  for (std::size_t s = 0; s < strs.size(); s++)
  {
    if (split.region[s] == split.t2_region.at(i))
    {
      const Stretch &st = strs[s];
      pieces.push_back(
          {st.chain, {st.t0, st.claims.front(), 0}, {st.t1, st.claims.back(), 1}});
    }
  }
  return pieces;
}

namespace
{

// THE BOUNDARIES OF THE SEAM (note 7.1 (b); P5-R23 (1)): per claim the ONE value of the
// boundary before it (between the claim before it in walk order and it) and of the boundary
// after it, matched by claim id: a home's span end where a home starts or ends there (P3b's
// value copied), else ClaimSet's t0_k of the claim after the boundary, or, for the claim
// that wraps a loop's canonical start (t0_k < 0), the t1_k of the claim before it; an open
// chain's last end is its last claim's t1_k (or its home's). A boundary's key is the claim
// after it (n_claims + c for the end of an open chain's last claim c).
struct Seam
{
  const ClaimSet &claims;
  const std::vector<SplitChain> &chains;
  std::vector<double> start;           // per claim: the boundary before it
  std::vector<std::int64_t> home_end;  // per claim: the home span it ends (-1 none)
  std::vector<double> home_xi1;        // that span's end

  Seam(const ClaimSet &cl, const SectionHomes &homes, const std::vector<SplitChain> &ch)
    : claims(cl), chains(ch)
  {
    const std::size_t n = cl.chain.size();
    std::vector<std::int64_t> home_start(n, -1);
    home_end.assign(n, -1);
    home_xi1.assign(n, 0.0);
    for (std::size_t h = 0; h + 1 < homes.claim_off.size(); h++)
    {
      // The home's claims in runs of consecutive ids on one chain, run r its span r.
      std::int64_t s = homes.span_off[h];
      for (auto k = homes.claim_off[h]; k < homes.claim_off[h + 1]; k++)
      {
        const std::int32_t c = homes.claim[k];
        const bool opens = k == homes.claim_off[h] || homes.claim[k - 1] + 1 != c ||
                           cl.chain[homes.claim[k - 1]] != cl.chain[c];
        if (opens && k != homes.claim_off[h])
        {
          s++;
        }
        if (s >= homes.span_off[h + 1] || homes.span_chain[s] != cl.chain[c])
        {
          throw std::invalid_argument(
              "MakeOwnerList: a section home's claims and spans differ");
        }
        if (opens)
        {
          home_start[c] = s;
        }
        const bool closes = k + 1 == homes.claim_off[h + 1] ||
                            homes.claim[k + 1] != c + 1 ||
                            cl.chain[homes.claim[k + 1]] != cl.chain[c];
        if (closes)
        {
          home_end[c] = s;
          home_xi1[c] = homes.span_xi1[s];
        }
      }
    }
    start.assign(n, 0.0);
    for (std::size_t c = 0; c < n; c++)
    {
      const std::int64_t p = Prev(static_cast<std::int32_t>(c));
      start[c] = (home_start[c] >= 0)           ? homes.span_xi0[home_start[c]]
                 : (p >= 0 && home_end[p] >= 0) ? home_xi1[p]
                 : (p < 0 || cl.t0_k[c] >= 0.0) ? cl.t0_k[c]
                                                : cl.t1_k[p];
    }
  }

  // The claim before c and after c in walk order (cyclic on a loop); -1 none.
  std::int64_t Prev(std::int32_t c) const
  {
    const auto [f, l] = ClaimRange(claims, claims.chain[c]);
    return (static_cast<std::size_t>(c) > f) ? c - 1
           : chains[claims.chain[c]].loop    ? static_cast<std::int64_t>(l) - 1
                                             : -1;
  }
  std::int64_t Next(std::int32_t c) const
  {
    const auto [f, l] = ClaimRange(claims, claims.chain[c]);
    return (static_cast<std::size_t>(c) + 1 < l) ? c + 1
           : chains[claims.chain[c]].loop        ? static_cast<std::int64_t>(f)
                                                 : -1;
  }
  std::int64_t StartKey(std::int32_t c) const { return c; }
  std::int64_t EndKey(std::int32_t c) const
  {
    const std::int64_t nx = Next(c);
    return nx >= 0 ? nx : static_cast<std::int64_t>(claims.chain.size()) + c;
  }
  double End(std::int32_t c) const
  {
    const std::int64_t nx = Next(c);
    return nx >= 0 ? start[nx] : (home_end[c] >= 0 ? home_xi1[c] : claims.t1_k[c]);
  }
};

}  // namespace

namespace
{

// An end of an owner's span before the list is written: its boundary's key (Seam's; -1 an
// end P5 makes, then own is its reading arclength before any turn, wrapped into [0, L) on a
// loop) and its value xi in P1's kept arclength.
struct SeamEnd
{
  std::int64_t key = -1;
  double own = 0.0, xi = 0.0;
  bool operator==(const SeamEnd &o) const
  {
    return key == o.key && (key >= 0 || own == o.own);
  }
};
struct SeamSpan
{
  std::int32_t chain = -1;
  SeamEnd lo, hi;
  bool whole = false;
};

// The ends of one list: a claim end by the seam; an end P5 makes converted ONCE per chain
// and value (7.1 (c)), both neighbours then reading the one result.
struct SeamEnds
{
  const std::vector<SplitChain> &chains;
  const Seam &seam;
  std::vector<std::vector<double>> xi;
  std::vector<std::map<double, double>> converted;

  SeamEnds(const std::vector<SplitChain> &ch, const Seam &s)
    : chains(ch), seam(s), converted(ch.size())
  {
    for (const SplitChain &c : ch)
    {
      xi.push_back(KeptArclength(c));
    }
  }
  SeamEnd OfClaim(std::int32_t c, std::uint8_t side) const
  {
    return side == 0 ? SeamEnd{seam.StartKey(c), 0.0, seam.start[c]}
                     : SeamEnd{seam.EndKey(c), 0.0, seam.End(c)};
  }
  SeamEnd Of(std::int32_t ch, const SplitEnd &e)
  {
    if (e.claim >= 0)
    {
      return OfClaim(e.claim, e.side);
    }
    const SplitChain &chain = chains[ch];
    double t = std::isnan(e.base) ? e.t : e.base;
    if (chain.loop)
    {
      const double L = chain.q.back();
      t = (t < 0.0) ? t + L : ((t >= L) ? t - L : t);
    }
    const auto [it, fresh] = converted[ch].try_emplace(t, 0.0);
    if (fresh)
    {
      it->second = KeptOfReading(chain, xi[ch], t);
    }
    return {-1, t, it->second};
  }
};

// An owner's spans as the list holds them: sorted by (chain, xi0); spans meeting on one
// chain joined (on a loop across its start too); a span from a boundary to itself on a loop
// is the whole loop (xi0 = xi1 = 0, WHOLE_LOOP: E1); a zero-length span is refused by name.
std::vector<SeamSpan> JoinSpans(std::vector<SeamSpan> s,
                                const std::vector<SplitChain> &chains)
{
  std::stable_sort(s.begin(), s.end(), [](const SeamSpan &u, const SeamSpan &v)
                   { return std::tie(u.chain, u.lo.xi) < std::tie(v.chain, v.lo.xi); });
  std::vector<SeamSpan> run, out;
  for (const SeamSpan &x : s)
  {
    if (!run.empty() && run.back().chain == x.chain && run.back().hi == x.lo)
    {
      run.back().hi = x.hi;
    }
    else
    {
      run.push_back(x);
    }
  }
  for (std::size_t i = 0; i < run.size();)
  {
    std::size_t j = i;
    while (j + 1 < run.size() && run[j + 1].chain == run[i].chain)
    {
      j++;
    }
    std::size_t first = i;
    if (j > i && chains[run[i].chain].loop && run[j].hi == run[i].lo)
    {
      run[j].hi = run[i].hi;
      first = i + 1;
    }
    out.insert(out.end(), run.begin() + first, run.begin() + j + 1);
    i = j + 1;
  }
  for (SeamSpan &x : out)
  {
    if (chains[x.chain].loop && x.lo == x.hi)
    {
      x.whole = true;
      x.lo.xi = x.hi.xi = 0.0;
    }
    else if (x.lo.xi == x.hi.xi)
    {
      throw std::invalid_argument(
          "MakeOwnerList: a zero-length span (OWNER-LIST-PARTITION)");
    }
  }
  return out;
}

}  // namespace

SplitOwners MakeOwnerList(const SplitOutcome &split, const ClaimSet &claims,
                          const SectionHomes &homes, const std::vector<SplitChain> &chains,
                          double tau_id)
{
  const Seam seam(claims, homes, chains);
  SeamEnds ends(chains, seam);
  struct Row
  {
    Row(std::uint8_t t, std::size_t o) : tier(t), origin(o) {}
    std::uint8_t tier = 0;
    std::size_t origin = 0;  // its index among the homes, t2, groups or TRUNC_COND runs
    std::vector<SeamSpan> spans;
    std::vector<std::int32_t> prov;
    std::int8_t reason = -1;
    std::uint8_t held = 0;  // bits 3-4 of the claims it holds (P5-R33 (C2))
  };
  std::vector<Row> rows;
  const auto held_of = [&](const std::vector<std::int32_t> &ids)
  {
    std::uint8_t bits = 0;
    for (const std::int32_t c : ids)
    {
      bits |= claims.flags[c] & (kClaimStationCheck | kClaimOpenFace);
    }
    return bits;
  };
  const std::size_t n_homes = homes.span_off.empty() ? 0 : homes.span_off.size() - 1;
  for (std::size_t h = 0; h < n_homes; h++)
  {
    Row r{kTierSectionHome, h};
    for (auto s = homes.span_off[h]; s < homes.span_off[h + 1]; s++)
    {
      SeamSpan x{homes.span_chain[s], {}, {}, false};
      x.lo.xi = homes.span_xi0[s];
      x.hi.xi = homes.span_xi1[s];
      x.whole = chains[x.chain].loop && x.lo.xi == x.hi.xi;
      r.spans.push_back(x);
    }
    r.prov.assign(homes.claim.begin() + homes.claim_off[h],
                  homes.claim.begin() + homes.claim_off[h + 1]);
    r.held = held_of(r.prov);
    rows.push_back(std::move(r));
  }
  const auto &strs = split.stretches.stretches;
  for (std::size_t i = 0; i < split.t2_region.size(); i++)
  {
    Row r{kTierCornerMember, i};
    for (std::size_t s = 0; s < strs.size(); s++)
    {
      if (split.region[s] == split.t2_region[i])
      {
        const Stretch &st = strs[s];
        r.spans.push_back({st.chain, ends.OfClaim(st.claims.front(), 0),
                           ends.OfClaim(st.claims.back(), 1), false});
        r.held |= held_of(st.claims);
      }
    }
    r.spans = JoinSpans(r.spans, chains);
    r.reason = SpansReason(CornerMemberPieces(split, i), claims, chains, tau_id);
    r.prov = {split.t2[i].member};
    rows.push_back(std::move(r));
  }
  for (std::size_t g = 0; g < split.groups.size(); g++)
  {
    const CappedGroup &grp = split.groups[g];
    Row r{grp.tier, g};
    for (const SplitPiece &s : grp.spans)
    {
      r.spans.push_back({s.chain, ends.Of(s.chain, s.lo), ends.Of(s.chain, s.hi), false});
    }
    r.spans = JoinSpans(r.spans, chains);
    r.reason = SpansReason(grp.spans, claims, chains, tau_id, &r.prov);
    r.held = held_of(r.prov);
    rows.push_back(std::move(r));
  }
  const auto &runs = split.stretches.trunc_runs;
  for (std::size_t i = 0; i < runs.size(); i++)
  {
    Row r{kTierRawTruncCond, i};
    r.spans.push_back({runs[i].chain, ends.OfClaim(runs[i].claims.front(), 0),
                       ends.OfClaim(runs[i].claims.back(), 1), false});
    r.spans = JoinSpans(r.spans, chains);
    std::uint32_t bits = 0;
    for (const std::int32_t c : runs[i].claims)
    {
      bits |= claims.reasons[c];
    }
    r.reason =
        bits == 0 ? std::int8_t(-1) : static_cast<std::int8_t>(std::countr_zero(bits));
    r.prov = runs[i].claims;
    std::sort(r.prov.begin(), r.prov.end());
    r.held = held_of(r.prov);
    rows.push_back(std::move(r));
  }
  for (const Row &r : rows)
  {
    if (r.spans.empty())
    {
      throw std::invalid_argument("MakeOwnerList: an owner without a span");
    }
  }
  // P5's order (12.2): (layer, P1 chain index, first span's xi0).
  std::vector<std::size_t> order(rows.size());
  for (std::size_t k = 0; k < order.size(); k++)
  {
    order[k] = k;
  }
  const auto key = [&](std::size_t k)
  {
    const SeamSpan &s = rows[k].spans.front();
    return std::make_tuple(chains[s.chain].layer, s.chain, s.lo.xi);
  };
  std::stable_sort(order.begin(), order.end(),
                   [&](std::size_t u, std::size_t v) { return key(u) < key(v); });
  SplitOwners out;
  OwnerList &o = out.list;
  o.span_off = o.prov_off = o.entry_off = o.band_off = o.facing_off = {0};
  out.home_row.assign(n_homes, -1);
  out.t2_row.assign(split.t2_region.size(), -1);
  out.group_row.assign(split.groups.size(), -1);
  out.trunc_row.assign(runs.size(), -1);
  for (const std::size_t k : order)
  {
    const Row &r = rows[k];
    const auto row = static_cast<std::int64_t>(o.tier.size());
    o.tier.push_back(r.tier);
    o.owner_id.push_back(row);
    bool whole = false;
    // The plan side's words (P5-R41): OFF-PLANE on the two cut families, UNDECIDED on every
    // tier.
    const bool cut_family = r.tier == kTierCornerMember || r.tier == kTierWindow;
    std::uint8_t side = 0;
    for (const SeamSpan &s : r.spans)
    {
      o.span_chain.push_back(s.chain);
      o.span_xi0.push_back(s.lo.xi);
      o.span_xi1.push_back(s.hi.xi);
      whole = whole || s.whole;
      const PlanSide p = chains[s.chain].side;
      side |= Undecided(p) ? kOwnerMetalSideUndecided : 0;
      side |= (cut_family && p == PlanSide::kOffPlane) ? kOwnerOffPlane : 0;
    }
    o.span_off.push_back(static_cast<std::int64_t>(o.span_chain.size()));
    o.prov.insert(o.prov.end(), r.prov.begin(), r.prov.end());
    o.prov_off.push_back(static_cast<std::int64_t>(o.prov.size()));
    o.reason.push_back(r.tier == kTierSectionHome ? std::int8_t(-1) : r.reason);
    const bool home = r.tier == kTierSectionHome;
    o.flags.push_back(static_cast<std::uint8_t>((home ? homes.flags[r.origin] : 0) |
                                                (whole ? kOwnerWholeLoop : 0) | r.held |
                                                side));
    if (home)
    {
      const std::size_t h = r.origin;
      o.entry.insert(o.entry.end(), homes.entry.begin() + homes.entry_off[h],
                     homes.entry.begin() + homes.entry_off[h + 1]);
      o.band.insert(o.band.end(), homes.band.begin() + homes.band_off[h],
                    homes.band.begin() + homes.band_off[h + 1]);
      o.facing.insert(o.facing.end(), homes.facing.begin() + homes.facing_off[h],
                      homes.facing.begin() + homes.facing_off[h + 1]);
    }
    o.entry_off.push_back(static_cast<std::int64_t>(o.entry.size()));
    o.band_off.push_back(static_cast<std::int64_t>(o.band.size()));
    o.facing_off.push_back(static_cast<std::int64_t>(o.facing.size()));
    o.varying.push_back(home ? homes.varying[r.origin] : std::uint8_t(0));
    const bool group = r.tier == kTierWindow || r.tier == kTierContent;
    const CappedGroup *grp = group ? &split.groups[r.origin] : nullptr;
    o.region.push_back(group ? grp->region : -1);
    o.e_in.push_back(group ? grp->e_in : -1.0);
    o.l_cap.push_back(group ? grp->l_cap : -1.0);
    o.diameter.push_back(group ? grp->diameter : -1.0);
    o.arclength.push_back(group ? grp->arclength : -1.0);
    (home                          ? out.home_row
     : r.tier == kTierCornerMember ? out.t2_row
     : r.tier == kTierRawTruncCond ? out.trunc_row
                                   : out.group_row)[r.origin] = row;
  }
  return out;
}

namespace
{

constexpr double kInf = std::numeric_limits<double>::infinity();

Point3 Plan(const Point3 &x)
{
  return {x[0], x[1], 0.0};
}

// The least plan distance of the segment [a, b] to the polylines S (exact, segment to
// segment; a polyline of one point read as a point).
double PlanDistance(const Point3 &a, const Point3 &b,
                    const std::vector<std::vector<Point3>> &S)
{
  double d = kInf;
  for (const std::vector<Point3> &P : S)
  {
    for (std::size_t i = 0; !P.empty() && i + 1 < std::max<std::size_t>(P.size(), 2); i++)
    {
      const Point3 &u = P[i], &v = P[std::min(i + 1, P.size() - 1)];
      d = std::min(d, SegmentSegmentDistance(Plan(a), Plan(b), Plan(u), Plan(v)));
    }
  }
  return d;
}

// True when the plan point x lies in the closed plan triangle t (the signs of the three
// edge cross products agree, zeros admitted).
bool InPlanTriangle(const Point3 &x, const std::array<Point3, 3> &t)
{
  double k[3];
  for (int i = 0; i < 3; i++)
  {
    const Point3 &a = t[i], &b = t[(i + 1) % 3];
    k[i] = (b[0] - a[0]) * (x[1] - a[1]) - (b[1] - a[1]) * (x[0] - a[0]);
  }
  return (k[0] >= 0.0 && k[1] >= 0.0 && k[2] >= 0.0) ||
         (k[0] <= 0.0 && k[1] <= 0.0 && k[2] <= 0.0);
}

}  // namespace

// THE AREA TEST of W1 (5.3 (iv)): the exact plan distance of a triangle to the polylines S:
// 0 when a point of S lies in it, else the least distance of its edges to S's segments (a
// segment crossing it meets an edge).
double PlanTriangleDistance(const std::array<Point3, 3> &t,
                            const std::vector<std::vector<Point3>> &S)
{
  for (const std::vector<Point3> &P : S)
  {
    for (const Point3 &x : P)
    {
      if (InPlanTriangle(x, t))
      {
        return 0.0;
      }
    }
  }
  double d = kInf;
  for (int i = 0; i < 3; i++)
  {
    d = std::min(d, PlanDistance(t[i], t[(i + 1) % 3], S));
  }
  return d;
}

namespace
{

// The least 3D distance of a triangle to the polylines S (base 13's exact segment-triangle
// distance per segment of S).
double TriangleDistance(const std::array<double, 9> &t,
                        const std::vector<std::vector<Point3>> &S)
{
  double d = kInf;
  for (const std::vector<Point3> &P : S)
  {
    for (std::size_t i = 0; !P.empty() && i + 1 < std::max<std::size_t>(P.size(), 2); i++)
    {
      d = std::min(d, SegmentTriangleDistance(P[i], P[std::min(i + 1, P.size() - 1)], t));
    }
  }
  return d;
}

// The conductor of the metal under kept segment k of a chain (5.3 (i)): P3b's
// conductor_of_subedge of SplitChain.seg_subedge[k]; -1 none.
std::int32_t SegmentConductor(const SplitChain &chain, std::size_t k,
                              const DeviceConductors &dc)
{
  const std::size_t segs = chain.loop ? chain.x.size() : chain.x.size() - 1;
  if (chain.seg_subedge.size() != segs)
  {
    throw std::invalid_argument("CutOf: a chain without the sub-edge of each kept segment");
  }
  const std::int64_t e = chain.seg_subedge[k];
  return (e >= 0 && static_cast<std::size_t>(e) < dc.conductor_of_subedge.size())
             ? dc.conductor_of_subedge[e]
             : kConductorNone;
}

// The kept segment of a chain holding reading arclength t (a loop's t taken modulo its
// length): k the largest with q_k <= t, at most the last segment.
std::size_t KeptSegmentAt(const SplitChain &chain, double t)
{
  const std::vector<double> &q = chain.q;
  if (chain.loop)
  {
    t -= std::floor(t / q.back()) * q.back();
  }
  const auto it = std::upper_bound(q.begin(), q.end(), t);
  const std::size_t k =
      (it == q.begin()) ? 0 : static_cast<std::size_t>(it - q.begin()) - 1;
  return std::min(k, q.size() - 2);
}

// THE METAL SIDE (rulings P5-R38, P5-R41): the order in which the cut takes items of chains
// (spans, or MetalInBox's kept segments; one chain's items consecutive): the run of a chain
// whose side is kMetalRight backward, as the same geometry walked metal-left gives it.
std::vector<std::size_t> MetalLeftOrder(const std::vector<std::int32_t> &chain_of,
                                        const std::vector<SplitChain> &chains)
{
  std::vector<std::size_t> order;
  for (std::size_t i = 0, j = 0; i < chain_of.size(); i = j)
  {
    for (j = i; j < chain_of.size() && chain_of[j] == chain_of[i]; j++)
    {
      order.push_back(j);
    }
    if (chains[chain_of[i]].side == PlanSide::kMetalRight)
    {
      std::reverse(order.begin() + static_cast<std::ptrdiff_t>(i), order.end());
    }
  }
  return order;
}

}  // namespace

PlanSide PlanSideOf(const EdgeClassification &c, const EdgeChain &ch, bool z_plane)
{
  if (!z_plane)
  {
    return PlanSide::kOffPlane;
  }
  const std::size_t n = ch.node.size();
  std::size_t left = 0, right = 0;
  for (std::size_t k = 0; k < ch.piece.size(); k++)
  {
    const Point3 &a = c.node[ch.node[k]], &b = c.node[ch.node[(k + 1) % n]];
    const Point3 &m = c.n_metal[ch.piece[k]];
    const double s = (b[0] - a[0]) * m[1] - (b[1] - a[1]) * m[0];  // MetalLeft's, exact
    left += (s > 0.0) ? 1 : 0;
    right += (s < 0.0) ? 1 : 0;
  }
  return (left > 0 && right > 0) ? PlanSide::kUndecidedBothSides
         : (left > 0)            ? PlanSide::kMetalLeft
         : (right > 0)           ? PlanSide::kMetalRight
                                 : PlanSide::kUndecidedNoDecider;
}

CutProblem CutOf(const std::vector<SplitPiece> &spans, const CutContext &cut)
{
  if (spans.empty())
  {
    throw std::invalid_argument("CutOf: a cut without a span");
  }
  const SplitParams &p = cut.p;
  const double r_cut = kModelCutR * p.R, r_g = (kModelCutR + kKeyMarginR) * p.R;
  CutProblem pb;
  std::vector<std::vector<Point3>> S;
  std::vector<std::int32_t> served_cond;
  std::vector<std::int32_t> span_chain;
  for (const SplitPiece &s : spans)
  {
    span_chain.push_back(s.chain);
  }
  for (const std::size_t j : MetalLeftOrder(span_chain, cut.chains))
  {
    const SplitPiece &s = spans[j];
    const SplitChain &chain = cut.chains[s.chain];
    const std::vector<double> ts = ChainTimes(chain, s.lo.t, s.hi.t);
    const std::size_t first = served_cond.size();
    S.emplace_back();
    pb.S.emplace_back();
    for (const double t : ts)
    {
      S.back().push_back(ChainPosition(chain, t));
      pb.S.back().push_back({S.back().back()[0], S.back().back()[1]});
    }
    for (std::size_t i = 0; i + 1 < ts.size(); i++)
    {
      const double mid = 0.5 * (ts[i] + ts[i + 1]);
      served_cond.push_back(
          SegmentConductor(chain, KeptSegmentAt(chain, mid), cut.conductors));
    }
    if (chain.side == PlanSide::kMetalRight)
    {
      std::reverse(S.back().begin(), S.back().end());
      std::reverse(pb.S.back().begin(), pb.S.back().end());
      std::reverse(served_cond.begin() + static_cast<std::ptrdiff_t>(first),
                   served_cond.end());
      pb.metal_side_reversed += static_cast<std::int64_t>(ts.size()) - 1;
    }
  }
  // The own layer and the facing layer (K18: the nearest other within MODEL_CUT_R R in z; a
  // tie by the lower z [B13 problem.py:302-305]).
  const std::int32_t own_layer = cut.chains[spans.front().chain].layer;
  pb.z0 = own_layer >= 0 ? cut.layer_z[own_layer] : S.front().front()[2];
  std::int32_t facing = -1;
  for (std::size_t l = 0; l < cut.layer_z.size(); l++)
  {
    const double dz = std::abs(cut.layer_z[l] - pb.z0);
    if (static_cast<std::int32_t>(l) != own_layer && dz > 0.0 && dz <= r_cut &&
        (facing < 0 ||
         std::make_pair(dz, cut.layer_z[l]) <
             std::make_pair(std::abs(cut.layer_z[facing] - pb.z0), cut.layer_z[facing])))
    {
      facing = static_cast<std::int32_t>(l);
    }
  }
  if (facing >= 0)
  {
    pb.zf = cut.layer_z[facing];
    pb.dz_R = std::abs(pb.zf - pb.z0) / p.R;
  }
  // OWN: the conductors (>= 0) under the SERVED pieces (5.3 (ii), K17).
  std::set<std::int32_t> own;
  for (const std::int32_t c : served_cond)
  {
    if (c >= 0)
    {
      own.insert(c);
    }
  }
  pb.own.assign(own.begin(), own.end());
  pb.refused_own_count = own.size() > static_cast<std::size_t>(kOwnConductorsMax);
  // THE ONE QUERY: S's plan box dilated by r_g, the own and facing layers, Q18's z range.
  MetalInBoxQuery box{kInf, -kInf, kInf, -kInf, {own_layer}};
  double zlo = kInf, zhi = -kInf;
  for (const std::vector<Point3> &P : S)
  {
    for (const Point3 &x : P)
    {
      box.x0 = std::min(box.x0, x[0] - r_g);
      box.x1 = std::max(box.x1, x[0] + r_g);
      box.y0 = std::min(box.y0, x[1] - r_g);
      box.y1 = std::max(box.y1, x[1] + r_g);
      zlo = std::min(zlo, x[2]);
      zhi = std::max(zhi, x[2]);
    }
  }
  if (facing >= 0)
  {
    box.layers.push_back(facing);
  }
  box.z_lo = zlo - r_g;
  box.z_hi = zhi + r_g;
  const MetalInBox found = cut.metal(box);
  // THE GATHER (4.6): the kept segments of the own and facing layers within r_g in plan of
  // S.
  struct Gathered
  {
    Point3 a, b;
    std::int32_t cond = kConductorNone;
    double d = 0.0;
  };
  std::array<std::vector<Gathered>, 2> sheet;
  for (const std::size_t i : MetalLeftOrder(found.kept_chain, cut.chains))
  {
    const SplitChain &chain = cut.chains[found.kept_chain[i]];
    const int s =
        chain.layer == own_layer ? 0 : ((facing >= 0 && chain.layer == facing) ? 1 : -1);
    const auto k = static_cast<std::size_t>(found.kept_seg[i]);
    const std::size_t k1 = (k + 1) % chain.x.size();
    const bool reversed = chain.side == PlanSide::kMetalRight;
    const Point3 &a = chain.x[reversed ? k1 : k], &b = chain.x[reversed ? k : k1];
    const double d = PlanDistance(a, b, S);
    if (s >= 0 && a != b && d <= r_g)
    {
      sheet[s].push_back({a, b, SegmentConductor(chain, k, cut.conductors), d});
      pb.metal_side_reversed += reversed ? 1 : 0;
      pb.side_raw |= Undecided(chain.side) ? kOwnerMetalSideUndecided : 0;
    }
  }
  // OFF-PLANE METAL IN THE CUT (P5-R42): a kept segment of an OFF-PLANE chain whose plan
  // projection lies within r_g of S, at any z. It lies on P3b's tilted walls (layer -1),
  // which the one query does not ask: one more query over the same plan box.
  MetalInBoxQuery walls{box.x0, box.x1, box.y0, box.y1, box.layers};
  walls.layers.push_back(-1);
  const MetalInBox tilted = cut.metal(walls);
  for (std::size_t i = 0; i < tilted.kept_chain.size(); i++)
  {
    const SplitChain &chain = cut.chains[tilted.kept_chain[i]];
    const auto k = static_cast<std::size_t>(tilted.kept_seg[i]);
    const Point3 &a = chain.x[k], &b = chain.x[(k + 1) % chain.x.size()];
    pb.side_raw |= (chain.side == PlanSide::kOffPlane && PlanDistance(a, b, S) <= r_g)
                       ? kOwnerOffPlane
                       : 0;
  }
  const auto in_own = [&own](std::int32_t c) { return c >= 0 && own.count(c) > 0; };
  for (int s = 0; s < 2; s++)
  {
    for (const Gathered &x : sheet[s])
    {
      pb.A.push_back({x.a[0], x.a[1]});
      pb.B.push_back({x.b[0], x.b[1]});
      pb.lab.push_back(static_cast<std::int8_t>(kLabFacingSheet * s +
                                                (in_own(x.cond) ? kLabOwn : kLabOther)));
      pb.cond.push_back(x.cond);
    }
  }
  std::size_t n_served = 0;
  for (const std::vector<Point3> &P : S)
  {
    for (std::size_t i = 0; i + 1 < P.size(); i++)
    {
      pb.A.push_back({P[i][0], P[i][1]});
      pb.B.push_back({P[i + 1][0], P[i + 1][1]});
      pb.lab.push_back(kLabServed);
      pb.cond.push_back(served_cond[n_served++]);
    }
  }
  // JGAP (5.3 (iii), K14): two own-sheet pieces in the cut on different conductors (>= 0)
  // closer than K14 R.
  const auto &o = sheet[0];
  for (std::size_t i = 0; i < o.size() && !pb.jgap; i++)
  {
    for (std::size_t j = i + 1; j < o.size() && !pb.jgap; j++)
    {
      pb.jgap =
          o[i].d <= r_cut && o[j].d <= r_cut && o[i].cond >= 0 && o[j].cond >= 0 &&
          o[i].cond != o[j].cond &&
          SegmentSegmentDistance(o[i].a, o[i].b, o[j].a, o[j].b) < kJunctionGapR * p.R;
    }
  }
  // W1 (5.3 (iv), K16): BY EDGE, else BY AREA over every facing-layer metal triangle.
  for (const Gathered &x : sheet[1])
  {
    pb.w1 = (x.d <= r_cut && x.cond >= 0 && !in_own(x.cond)) ? kW1ByEdge : pb.w1;
  }
  const EdgeClassification &ec = cut.metal_edges;
  const auto corners = [&ec](std::int64_t t)
  {
    const auto &v = ec.triangle[t];
    return std::array<Point3, 3>{ec.node[v[0]], ec.node[v[1]], ec.node[v[2]]};
  };
  for (std::size_t i = 0; i < found.triangle.size() && facing >= 0 && pb.w1 == kW1None; i++)
  {
    const std::int64_t t = found.triangle[i];
    const std::int32_t c = cut.conductors.conductor_of_triangle[t];
    if (cut.kept.layer[t] == facing && c >= 0 && !in_own(c) &&
        PlanTriangleDistance(corners(t), S) <= r_cut)
    {
      pb.w1 = kW1ByArea;
    }
  }
  // LEAVES-DEVICE (4.6, C7): an outer face of Q18's answer within MODEL_CUT_R R of S in 3D,
  // handed with its class; P5 marks and does not clip (6.5).
  for (const std::int64_t t : found.outer_triangle)
  {
    const std::uint8_t cls = cut.kept.outer_class[t];
    const auto v = corners(t);
    const std::array<double, 9> tri{v[0][0], v[0][1], v[0][2], v[1][0], v[1][1],
                                    v[1][2], v[2][0], v[2][1], v[2][2]};
    if (cls != kOuterNone && TriangleDistance(tri, S) <= r_cut)
    {
      pb.truncation_triangle.push_back(t);
      pb.truncation_class.push_back(cls);
    }
  }
  pb.leaves_device = !pb.truncation_triangle.empty();
  return pb;
}

std::vector<CutProblem> CutProblems(SplitOwners &owners, const SplitOutcome &split,
                                    const std::vector<CornerMember> &corners,
                                    const ClaimSet &claims, const CutContext &cut)
{
  std::vector<CutProblem> out;
  std::vector<std::pair<std::int64_t, std::size_t>> windows;
  for (std::size_t g = 0; g < split.groups.size(); g++)
  {
    if (split.groups[g].tier == kTierWindow)
    {
      windows.emplace_back(owners.group_row[g], g);
    }
  }
  std::sort(windows.begin(), windows.end());
  // THE PLAN SIDE (P5-R41, R42): an owner raw by a side word gets no problem; a cut that
  // finds one sets it on its owner and is not formed.
  std::vector<std::uint8_t> &flags = owners.list.flags;
  constexpr std::uint8_t side_words = kOwnerOffPlane | kOwnerMetalSideUndecided;
  for (const auto &[row, g] : windows)
  {
    if (flags.at(row) & side_words)
    {
      continue;
    }
    const CappedGroup &grp = split.groups[g];
    CutProblem pb = CutOf(grp.spans, cut);
    if (pb.side_raw != 0)
    {
      flags.at(row) |= pb.side_raw;
      continue;
    }
    pb.family = kFamilyWindow;
    pb.owner = row;
    pb.e_in = grp.e_in;
    pb.halved = grp.halved;
    pb.reason = SpansReason(grp.spans, claims, cut.chains, cut.p.tau_id);
    out.push_back(std::move(pb));
  }
  // THE CORNER CUTS (4.7): S = the served stretch with the class arms, a loop model's the
  // whole loop (C11); an open chain's S clipped to the chain. X6 is not applied: E_in is
  // information.
  for (const CornerMember &m : corners)
  {
    const SplitChain &chain = cut.chains[m.chain];
    if (Undecided(chain.side) || chain.side == PlanSide::kOffPlane)
    {
      continue;
    }
    const double L = chain.q.back();
    double a = m.loop_model ? 0.0 : m.ga - m.arm_l, b = m.loop_model ? L : m.gb + m.arm_r;
    if (!chain.loop)
    {
      a = std::max(a, 0.0);
      b = std::min(b, L);
    }
    const std::vector<SplitPiece> spans{{m.chain, {a}, {b}}};
    CutProblem pb = CutOf(spans, cut);
    pb.family = kFamilyCorner;
    pb.member = m.member;
    for (std::size_t i = 0; i < owners.t2_row.size(); i++)
    {
      const std::int64_t row = owners.t2_row[i];
      if (split.t2[i].member == m.member &&
          owners.list.span_chain[owners.list.span_off[row]] == m.chain)
      {
        pb.owner = row;
      }
    }
    if (pb.owner >= 0 && (flags.at(pb.owner) & side_words))
    {
      continue;
    }
    if (pb.side_raw != 0)
    {
      if (pb.owner >= 0)  // a member without a T2 row: its cut is not formed either
      {
        flags.at(pb.owner) |= pb.side_raw;
      }
      continue;
    }
    pb.e_in =
        Content(spans, cut.chains, cut.metal_edges, cut.layer_z, cut.metal, cut.p).e_in;
    pb.reason = SpansReason(spans, claims, cut.chains, cut.p.tau_id);
    pb.ga = m.ga;
    pb.gb = m.gb;
    pb.arm_l = m.arm_l;
    pb.arm_r = m.arm_r;
    pb.cls = m.cls;
    out.push_back(std::move(pb));
  }
  return out;
}

}  // namespace palace::identv2::split
