// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2provider.hpp"

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <numbers>
#include <set>
#include <string_view>
#include <utility>
#include "models/identificationv2firstorder.hpp"
#include "models/identificationv2kernels.hpp"
#include "models/identificationv2sitesprovider.hpp"

namespace palace::identv2
{

namespace
{

namespace S = sites_provider;
constexpr double kR = kRStatementUm;

// SEAM_BITS[name] of the statement (kSeamBits).
constexpr std::uint32_t SeamBitOf(std::string_view name)
{
  for (const auto &b : kSeamBits)
  {
    if (b.name == name)
    {
      return b.bit;
    }
  }
  return 0;
}
constexpr std::uint32_t kSVtxBit = SeamBitOf("S-VTX");

}  // namespace

ArmSub ArmSubOf(const SubCluster &sb)
{
  return ArmSub{sb.a, sb.b, sb.kind, Radians(sb.theta), sb.L * kR, sb.F_theta};
}

double RadiusArc(double th_rad, double L_um, const StatementCalls &calls)
{
  return calls.arc_length_of(L_um) / PyMax(std::abs(th_rad), 1e-300);
}

std::optional<double> FRadius(const Guard &guard, double th_rad, double L_um,
                              std::optional<double> F_L, std::optional<double> F_th,
                              const StatementCalls &calls)
{
  const auto FLa = FArcLength(guard, L_um, F_L);
  if (!FLa)
  {
    return std::nullopt;
  }
  const double a = PyMax(std::abs(th_rad), 1e-300);
  return *FLa / a + calls.arc_length_of(L_um) * OrZero(F_th) / (a * a);  // a ** 2: a factor
}

namespace
{

// rec(nm, inh, near) [PRh:162]: the class's EFFECTIVE arm and tail in um.
ArmClassReading ClassReading(const ArmClass &c, bool inherited, bool near)
{
  return ArmClassReading{c.name, c.effective_arm * kR,
                         c.effective_tail ? std::optional<double>(*c.effective_tail * kR)
                                          : std::nullopt,
                         inherited, near};
}

// sorted((v['par'], nm) for the classes of a kind and a convexity) [PRh:149, 154], Python's
// tuple order (par, then the name); reverse: descending.
std::vector<const ArmClass *> SortedClasses(const ArmTable &table, ArmKind kind,
                                            bool convex, bool reverse)
{
  std::vector<const ArmClass *> out;
  for (const auto &c : table.classes)
  {
    if (c.kind == kind && c.convex == convex)
    {
      out.push_back(&c);
    }
  }
  std::sort(out.begin(), out.end(),
            [reverse](const ArmClass *x, const ArmClass *y)
            {
              return reverse ? std::pair(y->par, y->name) < std::pair(x->par, x->name)
                             : std::pair(x->par, x->name) < std::pair(y->par, y->name);
            });
  return out;
}

// arm_class's convex fillet rule [PRh:163-172]: the F family (turning <= 100 deg) or the U
// family (100-200 deg) by the largest measured radius <= its own; none: the vertex rule.
std::optional<ArmClassReading> FilletClass(const Guard &guard, const ArmSub &sb, double th,
                                           const ArmTable &table,
                                           const StatementCalls &calls)
{
  const double r_ = RadiusArc(sb.Th, sb.L, calls) / kR;
  // R19H.A-2: the radius (arc length over |Theta|, in R) takes A-2's ratio form.
  const double Fr = r_ * (1.0 / PyMax(calls.arc_length_of(sb.L), 1e-300) +
                          OrZero(sb.F_Th) / PyMax(std::abs(sb.Th), 1e-300));
  std::optional<ArmKind> fam;
  if (guard.Cmp(S::kprov_148_21, 100.0, CmpOp::kLt, th, std::nullopt, 0.0, sb.F_Th) &&
      guard.Cmp(S::kprov_148_21b, th, CmpOp::kLe, 200.0, std::nullopt, 0.0, sb.F_Th))
  {
    fam = ArmKind::U;
  }
  else if (guard.Cmp(S::kprov_148_54, th, CmpOp::kLe, 100.0, std::nullopt, 0.0, sb.F_Th))
  {
    fam = ArmKind::F;
  }
  for (const ArmClass *c :
       fam ? SortedClasses(table, *fam, true, true) : std::vector<const ArmClass *>{})
  {
    const double rad = c->par;
    if (guard.Cmp(S::kprov_151_15, rad, CmpOp::kLe, r_ + 1e-9, r_, 1e-9, Fr))
    {
      const bool inh =
          guard.Cmp(S::kprov_152_31, std::abs(rad - r_), CmpOp::kGt, 1e-6, 0.0, 1e-6, Fr);
      const bool near = guard.Cmp(S::kprov_152_53, std::abs(r_ - rad), CmpOp::kLe,
                                  0.02 * rad, std::nullopt, 0.0, Fr);
      return ClassReading(*c, inh, near);
    }
  }
  return std::nullopt;
}

}  // namespace

ArmClassReading ArmClassOf(const Guard &guard, const ArmSub &sb, bool metal_left,
                           const ArmTable &table, const StatementCalls &calls)
{
  const double th = std::abs(Degrees(sb.Th));
  const bool convex = guard.Cmp(S::kprov_143_14, sb.Th, CmpOp::kGt, 0.0, std::nullopt, 0.0,
                                sb.F_Th) == metal_left;
  if (sb.kind == 'F' && convex)
  {
    if (auto c = FilletClass(guard, sb, th, table, calls))
    {
      return *c;
    }
  }
  const auto V = SortedClasses(table, ArmKind::V, convex, false);
  bool near = false;
  for (std::size_t i = 0; i < 2 * V.size() && !near; i++)  // any(): the first true ends it
  {
    const double e = V[i / 2]->par + (i % 2 == 0 ? -kArmTolDeg : kArmTolDeg);
    near = guard.Cmp(S::kprov_155_15, std::abs(th - e), CmpOp::kLe, kArmBandDeg,
                     std::nullopt, 0.0, sb.F_Th);
  }
  for (const ArmClass *c : V)
  {
    if (guard.Cmp(S::kprov_157_11, std::abs(th - c->par), CmpOp::kLe, kArmTolDeg,
                  std::nullopt, 0.0, sb.F_Th))
    {
      return ClassReading(*c, false, near);
    }
  }
  for (const ArmClass *c : V)
  {
    if (guard.Cmp(S::kprov_160_11, c->par, CmpOp::kGt, th, std::nullopt, 0.0, sb.F_Th))
    {
      return ClassReading(*c, true, near);
    }
  }
  return ArmClassReading{"UNMEASURED", std::nullopt, std::nullopt, true, near};
}

bool InWindowClass(const Guard &guard, const ArmSub &sb, bool metal_left,
                   const ArmTable &table)
{
  const double th = std::abs(Degrees(sb.Th));
  const bool cvx = guard.Cmp(S::kprov_168_11, sb.Th, CmpOp::kGt, 0.0, std::nullopt, 0.0,
                             sb.F_Th) == metal_left;
  // a concave fillet takes the vertex rule of its turning (arm_class): a concave vertex
  // window class holds it too
  if (!(sb.kind == 'V' || (sb.kind == 'F' && !cvx)))
  {
    return false;
  }
  for (const auto &w : table.window_classes)
  {
    if (w.kind == "V" && w.convex == cvx &&
        guard.Cmp(S::kprov_171_58, w.lo, CmpOp::kLt, th, std::nullopt, 0.0, sb.F_Th) &&
        guard.Cmp(S::kprov_171_58b, th, CmpOp::kLe, w.hi, std::nullopt, 0.0, sb.F_Th))
    {
      return true;
    }
  }
  return false;
}

namespace
{

using ClassedSubs = std::vector<std::pair<const ArmSub *, ArmClassReading>>;

// member_arms beyond the window class [PRh:258-278]: an UNMEASURED sub-cluster gives the
// largest effective arm at both ends; else at each end the largest (class arm - its
// distance to that end), at least ell, the tails likewise; the lone class's name ('+'
// inherited) or COMPOUND.
ArmRecord MeasuredArms(const ClassedSubs &cl, std::size_t n_gr, double ell, double A,
                       double B, double last, const ArmTable &table, ArmRecord out)
{
  if (std::any_of(cl.begin(), cl.end(), [](const auto &c) { return !c.second.arm; }))
  {
    double big = table.classes.front().effective_arm;
    for (const auto &c : table.classes)
    {
      big = PyMax(big, c.effective_arm);
    }
    out.mL = out.mR = PyMax(ell, big * kR), out.tL = out.tR = last;
    out.cls = "UNMEASURED", out.unmeas = true;
    return out;
  }
  double mL = ell, mR = ell;
  for (const auto &[sb, c] : cl)
  {
    mL = PyMax(mL, *c.arm - (sb->a - A));
  }
  for (const auto &[sb, c] : cl)
  {
    mR = PyMax(mR, *c.arm - (B - sb->b));
  }
  double tL = mL, tR = mR;
  for (const auto &[sb, c] : cl)
  {
    tL = PyMax(tL, c.tail.value_or(last) - (sb->a - A));
  }
  for (const auto &[sb, c] : cl)
  {
    tR = PyMax(tR, c.tail.value_or(last) - (B - sb->b));
  }
  out.mL = mL, out.mR = mR, out.tL = tL, out.tR = tR;
  const auto &c0 = cl.front().second;
  out.cls =
      (n_gr == 1 && cl.size() == 1) ? c0.name + (c0.inherited ? "+" : "") : "COMPOUND";
  out.open_tail =
      std::any_of(cl.begin(), cl.end(), [](const auto &c) { return !c.second.tail; });
  return out;
}

}  // namespace

ArmRecord MemberArms(const Guard &guard, std::span<const ArmSub> gr, bool metal_left,
                     double ell, double A, double B, const ArmTable &table,
                     const StatementCalls &calls)
{
  ClassedSubs cl;
  for (const auto &sb : gr)
  {
    if (sb.kind == 'V' || sb.kind == 'F')
    {
      cl.emplace_back(&sb, ArmClassOf(guard, sb, metal_left, table, calls));
    }
  }
  ArmRecord out{0.0,          0.0,   ell,   ell,   ell,         ell,
                std::nullopt, false, false, false, std::nullopt};
  if (cl.empty())
  {
    return out;
  }
  const double last = kArmLastR * kR;
  out.near = std::any_of(cl.begin(), cl.end(), [](const auto &c) { return c.second.near; });
  for (const auto &[sb, c] : cl)  // any(): the first true ends it
  {
    if (!c.arm && InWindowClass(guard, *sb, metal_left, table))
    {
      // R14.B-5: a window over its owned extent (no arm); the own sections beyond carry the
      // open tail (flagged, never provided)
      out.tL = out.tR = last, out.cls = "WINDOW-CLASS", out.open_tail = true;
      return out;
    }
  }
  return MeasuredArms(cl, gr.size(), ell, A, B, last, table, out);
}

ArmRecord MemberArm(const Guard &guard, const Member &cl, const ChainReading &reading,
                    const ArmTable &table, const StatementCalls &calls)
{
  std::vector<ArmSub> gr;
  for (const auto &sb : cl.subs)
  {
    gr.push_back(ArmSubOf(sb));
  }
  double ga = gr.front().a, gb = gr.front().b;
  for (const auto &x : gr)
  {
    ga = PyMin(ga, x.a), gb = PyMax(gb, x.b);
  }
  ArmRecord out =
      MemberArms(guard, gr, reading.metal_left, reading.p.ell * kR, ga, gb, table, calls);
  out.ga = ga, out.gb = gb;
  return out;
}

std::vector<double> ClassEdgesNear(const Guard &guard, const SubCluster &sb,
                                   bool metal_left, const ArmTable &table)
{
  const double th = std::abs(sb.theta);
  const bool cvx = guard.Cmp(S::kprov_178_11, sb.theta, CmpOp::kGt, 0.0, std::nullopt, 0.0,
                             sb.F_theta) == metal_left;
  if (!(sb.kind == 'V' || (sb.kind == 'F' && !cvx)) ||
      guard.Cmp(S::kprov_179_69, th, CmpOp::kLe, 1e-9, 0.0, 1e-9, sb.F_theta))
  {
    return {};
  }
  std::vector<double> out;
  for (const auto &e : table.class_edges)
  {
    if (e.kind == "V" && e.convex == cvx &&
        guard.Cmp(S::kprov_182_65, std::abs(th - e.deg), CmpOp::kLe, e.band_deg,
                  std::nullopt, 0.0, sb.F_theta))
    {
      out.push_back(e.deg);
    }
  }
  return out;
}

namespace
{

// _risks' fillet clause [PRh:516-526] (sites prov:486:33, 489:19 / 19b, 492:19): a fillet
// whose radius, its L moved by the suite's dL bar (0.3 R + 10 %), crosses a measured radius
// (radii: the table's F / U radii, sorted and distinct), or whose turning lies within the
// dTheta bar of the F / U edges. Both clauses are read (the file's two ifs).
bool FilletClassRisk(const Guard &guard, const SubCluster &sb,
                     const std::vector<double> &radii, const StatementCalls &calls)
{
  const double th = std::abs(Radians(sb.theta));
  if (!(sb.kind == 'F' &&
        guard.Cmp(S::kprov_486_33, th, CmpOp::kGt, 1e-9, 0.0, 1e-9, sb.F_theta)))
  {
    return false;
  }
  const double dL = 0.3 + 0.1 * sb.L;
  std::array<double, 2> r{};
  for (std::size_t k = 0; k < 2; k++)
  {
    const double sg = k == 0 ? -1.0 : 1.0;
    r[k] = RadiusArc(th, PyMax(sb.L + sg * dL, 0.0) * kR, calls) / kR;
  }
  // 19i v2 (F): r_hi's coded factor, L + dL carrying 1.1 F_L (prov:489:19b; 489:19 keeps
  // round 19h's guard, FOFF)
  const auto F_hi = sb.F_L ? FRadius(guard, th, PyMax(sb.L + 1.0 * dL, 0.0) * kR,
                                     (1.0 + 0.1 * 1.0) * *sb.F_L, sb.F_theta, calls)
                           : std::nullopt;
  const auto F_hi_R = F_hi ? std::optional<double>(*F_hi / kR) : std::nullopt;
  const bool crosses = std::any_of(
      radii.begin(), radii.end(),
      [&](double x)
      {
        return guard.Cmp(S::kprov_489_19, x, CmpOp::kGe, r[0] - 1e-9, r[0], -1e-9) &&
               guard.Cmp(S::kprov_489_19b, x, CmpOp::kLe, r[1] + 1e-9, r[1], 1e-9, F_hi_R);
      });
  const bool fu = std::any_of(
      kFuEdgesDeg.begin(), kFuEdgesDeg.end(),
      [&](double x)
      {
        return guard.Cmp(S::kprov_492_19, std::abs(std::abs(sb.theta) - x), CmpOp::kLe,
                         kDThetaBarDeg, std::nullopt, 0.0, sb.F_theta);
      });
  return crosses || fu;
}

// _risks' record clause [PRh:547-553] (sites prov:517:19, 520:14, 521:19 / 37): a coarse
// chord (np.nan_to_num(sag) > rec_lo sigma_stable R) whose start or end node lies inside
// the owned extent ('decomp'); the ends listed starts first, then ends (np.r_).
void CoarseChordRisk(const Guard &guard, const ChainReading &reading, const Member &cl,
                     std::set<std::string> &rk)
{
  const auto &at = reading.atoms;
  const std::size_t n = at.s.size();
  std::vector<double> sag(at.record_c.sag);
  for (double &x : sag)
  {
    x = std::isnan(x) ? 0.0 : std::isinf(x) ? std::copysign(DBL_MAX, x) : x;
  }
  const double lim = reading.p.rec_lo * reading.p.sigma_stable * kR;
  const auto big = guard.Cmp(S::kprov_517_19, sag, CmpOp::kGt, lim);
  std::vector<std::size_t> bad;
  for (std::size_t i = 0; i < big.size(); i++)
  {
    bad.insert(bad.end(), big[i] ? 1 : 0, i);
  }
  if (bad.empty())
  {
    return;
  }
  std::vector<double> rel;
  for (std::size_t j = 0; j < 2 * bad.size(); j++)
  {
    const std::size_t b = bad[j % bad.size()],
                      e = at.closed ? (b + 1) % n : std::min(b + 1, n - 1);
    rel.push_back(at.s[j < bad.size() ? b : e] - cl.a);
  }
  rel = at.closed ? guard.Mod(S::kprov_520_14, rel, at.T) : rel;
  const double w = cl.b - cl.a;
  const auto m1 = guard.Cmp(S::kprov_521_19, rel, CmpOp::kGe, -1e-12, Tied(0.0, -1e-12));
  const auto m2 = guard.Cmp(S::kprov_521_37, rel, CmpOp::kLe, w + 1e-12, Tied(w, 1e-12));
  for (std::size_t i = 0; i < rel.size(); i++)
  {
    if (m1[i] && m2[i])
    {
      rk.insert("decomp");
    }
  }
}

// _risks' fold and record clauses [PRh:539-553] (sites prov:510-521): an S-FOLD within
// ell_C of the member ('decomp', 'fold'); a coarse chord (sag > rec_lo sigma_stable R) with
// an end inside the owned extent ('decomp').
void FoldAndChordRisks(const Guard &guard, const ChainReading &reading, const Member &cl,
                       std::set<std::string> &rk)
{
  const auto &at = reading.atoms;
  const double T = at.T, ell = reading.p.ell * kR;
  if (!at.folds.empty())
  {
    std::vector<double> rf(at.folds.size());
    std::transform(at.folds.begin(), at.folds.end(), rf.begin(),
                   [&](double x) { return x - cl.a; });
    rf = at.closed ? guard.Mod(S::kprov_510_13, rf, T) : rf;
    const auto m1 = guard.Cmp(S::kprov_511_19, rf, CmpOp::kGe, -reading.p.ell * kR);
    const auto m2 = guard.Cmp(S::kprov_511_43, rf, CmpOp::kLe, cl.b - cl.a + ell);
    bool hit = false;
    for (std::size_t i = 0; i < rf.size(); i++)
    {
      hit = hit || (m1[i] && m2[i]);
    }
    if (hit)
    {
      rk.insert({"decomp", "fold"});
    }
  }
  CoarseChordRisk(guard, reading, cl, rk);
}

}  // namespace

std::set<std::string> MemberRisks(const Guard &guard, const ChainReading &reading,
                                  const Member &cl, const ArmTable &table,
                                  const StatementCalls &calls)
{
  std::set<std::string> rk;
  if (MemberArm(guard, cl, reading, table, calls).near)
  {
    rk.insert("class");
  }
  std::vector<double> radii;  // sorted({par of the F / U classes})
  for (const auto &c : table.classes)
  {
    radii.insert(radii.end(), c.kind != ArmKind::V ? 1 : 0, c.par);
  }
  std::sort(radii.begin(), radii.end());
  radii.erase(std::unique(radii.begin(), radii.end()), radii.end());
  for (const auto &sb : cl.subs)
  {
    const bool fillet = FilletClassRisk(guard, sb, radii, calls);
    const bool edge = !ClassEdgesNear(guard, sb, reading.metal_left, table).empty();
    if (fillet || edge)
    {
      rk.insert("class");
    }
  }
  // S-VTX on any of 9 points read over the member ('kind' and, R14.A-2c, 'vjoin')
  const auto &at = reading.atoms;
  std::vector<double> q(9);
  for (std::size_t i = 0; i < q.size(); i++)
  {
    const double f = i == 8 ? 1.0 : static_cast<double>(i) * 0.125;  // np.linspace(0, 1, 9)
    q[i] = cl.a + f * (cl.b - cl.a);
    q[i] = at.closed ? NumpyMod(q[i], at.T) : q[i];
  }
  const auto o = calls.read(guard, reading, q);
  if (std::any_of(o.mask.begin(), o.mask.end(),
                  [](std::uint32_t m) { return m & kSVtxBit; }))
  {
    rk.insert("kind");
    if (kVtxDecomp)
    {
      rk.insert("vjoin");
    }
  }
  if (std::any_of(cl.near.begin(), cl.near.end(),
                  [](const std::string &x) { return x == "S-CONC" || x == "S-JOIN"; }))
  {
    rk.insert("decomp");
  }
  if (cl.mnear)
  {
    rk.insert("merge");
  }
  FoldAndChordRisks(guard, reading, cl, rk);
  return rk;
}

namespace
{

// max(v['arm'] for v in tab.values()) * R: the largest effective arm (um).
double LargestArm(const ArmTable &table)
{
  double big = table.classes.front().effective_arm;
  for (const auto &c : table.classes)
  {
    big = PyMax(big, c.effective_arm);
  }
  return big * kR;
}

// A vertex of turning th (deg, its sign by cvx) read by arm_class with the factor F: its
// arm (um), the largest arm when UNMEASURED.
double VertexArm(const Guard &guard, double th, bool cvx, bool ml, double F,
                 const ArmTable &table, const StatementCalls &calls)
{
  const ArmSub v{0.0, 0.0, 'V', Radians(cvx == ml ? th : -th), 0.0, F};
  const auto c = ArmClassOf(guard, v, ml, table, calls);
  return c.arm ? *c.arm : LargestArm(table);
}

// _decomp_arms(cl, p, tab, risk) [PRh:468-489] (sites prov:450:74, 456:53): per sign the
// arm of one vertex of the member's summed turning of that sign + the dTheta bar, and the
// U-turn classes' arms when it holds a fillet and turns more than 100 deg.
std::vector<double> DecompArms(const Guard &guard, const Member &cl, bool ml,
                               const ArmTable &table, const StatementCalls &calls)
{
  std::vector<double> out;
  for (bool cvx : {true, false})
  {
    std::vector<double> th_i, F_i;
    bool fillet = false;
    for (const auto &sb : cl.subs)
    {
      if ((sb.kind == 'V' || sb.kind == 'F') &&
          (guard.Cmp(S::kprov_450_74, sb.theta, CmpOp::kGt, 0.0, std::nullopt, 0.0,
                     sb.F_theta) == ml) == cvx)
      {
        th_i.push_back(std::abs(sb.theta)), F_i.push_back(OrZero(sb.F_theta));
        fillet = fillet || sb.kind == 'F';
      }
    }
    if (th_i.empty())
    {
      continue;
    }
    const double th = Fsum(th_i) + kDThetaBarDeg;  // the one sum rule (sum19i)
    const double F_s = Fsum(F_i);                  // R19H.A-2
    out.push_back(VertexArm(guard, th, cvx, ml, F_s, table, calls));
    if (fillet && guard.Cmp(S::kprov_456_53, th, CmpOp::kGt, 100.0, std::nullopt, 0.0, F_s))
    {
      for (const auto &x : table.classes)
      {
        if (x.kind == ArmKind::U && x.convex == cvx)
        {
          out.push_back(x.effective_arm * kR);
        }
      }
    }
  }
  return out;
}

// _vjoin_floor(cl, p, tab) [PRh:492-504] (sites prov:467:89, 468:11): the shortest arm a
// join / split of the member's vertex groups can give (um): per sign a vertex of 1 /
// n_sub_max of the summed turning (- arm_band_deg) less the hull's length; at least ell_C.
std::vector<double> VjoinFloor(const Guard &guard, const Member &cl, bool ml, double ell,
                               int n_sub_max, const ArmTable &table,
                               const StatementCalls &calls)
{
  double gb = cl.subs.front().b, ga = cl.subs.front().a;
  for (const auto &sb : cl.subs)
  {
    gb = PyMax(gb, sb.b), ga = PyMin(ga, sb.a);
  }
  const double hull = gb - ga;
  std::vector<double> out;
  for (bool cvx : {true, false})
  {
    std::vector<double> th_i, F_i;
    for (const auto &sb : cl.subs)
    {
      const bool vf = sb.kind == 'V' || sb.kind == 'F';
      if (vf && (guard.Cmp(S::kprov_467_89, sb.theta, CmpOp::kGt, 0.0, std::nullopt, 0.0,
                           sb.F_theta) == ml) == cvx)
      {
        th_i.push_back(std::abs(sb.theta));
      }
      F_i.insert(F_i.end(), vf ? 1 : 0, OrZero(sb.F_theta));
    }
    const double th = Fsum(th_i);  // the one sum rule (sum19i)
    const double F_s = Fsum(F_i);  // R19H.A-2
    if (guard.Cmp(S::kprov_468_11, th, CmpOp::kGt, 0.0, std::nullopt, 0.0, F_s))
    {
      const double t = PyMax(th / n_sub_max - kArmBandDeg, 1e-3);
      const double a = VertexArm(guard, t, cvx, ml, F_s / n_sub_max, table, calls);
      out.push_back(PyMax(ell, a - hull));
    }
  }
  if (out.empty())
  {
    return {ell};
  }
  double least = out.front();
  for (double x : out)
  {
    least = PyMin(least, x);
  }
  return {least};
}

// cl with its sub-cluster j read otherwise (dict(cl, subs=subs[:j] + [alt] + subs[j +
// 1:])).
Member WithSub(const Member &cl, std::size_t j, char kind, double theta, double L)
{
  Member alt = cl;
  alt.subs[j].kind = kind, alt.subs[j].theta = theta, alt.subs[j].L = L;
  return alt;
}

// The arms of a member read otherwise, added to the variants (L_.add, R_.add).
void AddArms(const ArmRecord &v, std::vector<double> &L_, std::vector<double> &R_)
{
  L_.push_back(v.mL), R_.push_back(v.mR);
}

// _arm_variants' 'class' variants, (a) every sub-cluster's turning moved by -+
// (arm_band_deg
// + 1e-6) deg and its L by the dL bar (a fillet 0.3 R + 10 %, else 2 %) [PRh:414-423]
// (site prov:387:40).
void ClassMovedVariants(const Guard &guard, const Member &cl, const ChainReading &reading,
                        const ArmTable &table, const StatementCalls &calls,
                        std::vector<double> &L_, std::vector<double> &R_)
{
  for (double sg : {-1.0, 1.0})
  {
    Member alt = cl;
    for (auto &sb : alt.subs)
    {
      const double th0 = sb.theta, L0 = sb.L;
      const double th =
          th0 + sg * guard.Sign(S::kprov_387_40, th0, sb.F_theta) * (kArmBandDeg + 1e-6);
      const double dL = sb.kind == 'F' ? 0.3 + 0.1 * L0 : 0.02 * L0;
      sb.L = th0 != 0.0 ? PyMax(L0 + sg * dL, 1e-6) * std::abs(th / th0) : L0;
      sb.theta = th;
    }
    AddArms(MemberArm(guard, alt, reading, table, calls), L_, R_);
  }
}

// _arm_variants' 'class' variants, (b) a fillet within the dTheta bar of the F / U edges
// (R14.A-4; sites prov:397:41, 399:51) and (c) a sub-cluster near a concave class edge
// (R15.A-1; site prov:407:47), each read at the edge -+ 0.01 deg [PRh:424-441].
void ClassEdgeVariants(const Guard &guard, const Member &cl, const ChainReading &reading,
                       const ArmTable &table, const StatementCalls &calls,
                       std::vector<double> &L_, std::vector<double> &R_)
{
  auto at_edges = [&](std::size_t j, double x, SiteRef site)
  {
    const auto &sb = cl.subs[j];
    for (double t : {x - 0.01, x + 0.01})
    {
      const double th = guard.Sign(site, sb.theta, sb.F_theta) * t;
      const Member alt = WithSub(cl, j, sb.kind, th, sb.L * t / std::abs(sb.theta));
      AddArms(MemberArm(guard, alt, reading, table, calls), L_, R_);
    }
  };
  for (std::size_t j = 0; j < cl.subs.size(); j++)
  {
    for (double x : kFuEdgesDeg)
    {
      const auto &sb = cl.subs[j];
      if (sb.kind == 'F' &&
          guard.Cmp(S::kprov_397_41, std::abs(std::abs(sb.theta) - x), CmpOp::kLe,
                    kDThetaBarDeg, std::nullopt, 0.0, sb.F_theta))
      {
        at_edges(j, x, S::kprov_399_51);
      }
    }
  }
  for (std::size_t j = 0; j < cl.subs.size(); j++)
  {
    for (double x : ClassEdgesNear(guard, cl.subs[j], reading.metal_left, table))
    {
      at_edges(j, x, S::kprov_407_47);
    }
  }
}

// _arm_variants' 'kind' variants (R13.G-5 (b)) [PRh:441-451]: each vertex read as a fillet
// of L + the dL bar, each fillet as a vertex, one at a time.
void KindVariants(const Guard &guard, const Member &cl, const ChainReading &reading,
                  const ArmTable &table, const StatementCalls &calls,
                  std::vector<double> &L_, std::vector<double> &R_)
{
  for (std::size_t j = 0; j < cl.subs.size(); j++)
  {
    const auto &sb = cl.subs[j];
    if (sb.kind != 'V' && sb.kind != 'F')
    {
      continue;
    }
    const Member alt = sb.kind == 'V'
                           ? WithSub(cl, j, 'F', sb.theta, sb.L + 0.3 + 0.1 * sb.L)
                           : WithSub(cl, j, 'V', sb.theta, sb.L);
    AddArms(MemberArm(guard, alt, reading, table, calls), L_, R_);
  }
}

// _arm_variants' 'decomp' / 'vjoin' variants (R14.A-3) [PRh:452-464] (site prov:424:16):
// with S-FOLD every class's arm of the member's signs and ell_C; else the bounded arms and
// ell_C ('decomp') or the vjoin floor ('vjoin' only).
std::vector<double> DecompVariants(const Guard &guard, const Member &cl,
                                   const ChainReading &reading, const ArmTable &table,
                                   const StatementCalls &calls,
                                   const std::set<std::string> &risk)
{
  const bool ml = reading.metal_left;
  const double ell = reading.p.ell * kR;
  std::set<bool> cvx;
  for (const auto &sb : cl.subs)
  {
    cvx.insert(guard.Cmp(S::kprov_424_16, sb.theta, CmpOp::kGt, 0.0, std::nullopt, 0.0,
                         sb.F_theta) == ml);
  }
  std::vector<double> arms;
  if (risk.count("fold") || !kDecompBound)
  {
    for (const auto &c : table.classes)
    {
      arms.insert(arms.end(), cvx.count(c.convex), c.effective_arm * kR);
    }
    arms.push_back(ell);
    return arms;
  }
  arms = DecompArms(guard, cl, ml, table, calls);
  if (risk.count("decomp"))
  {
    arms.push_back(ell);
    return arms;
  }
  const auto floor = VjoinFloor(guard, cl, ml, ell, reading.p.n_sub_max, table, calls);
  arms.insert(arms.end(), floor.begin(), floor.end());
  return arms;
}

}  // namespace

ArmVariants MemberArmVariants(const Guard &guard, const Member &cl,
                              const ChainReading &reading, const ArmTable &table,
                              const StatementCalls &calls,
                              const std::set<std::string> &risk)
{
  ArmVariants out{MemberArm(guard, cl, reading, table, calls), {}, {}};
  out.L = {out.nom.mL}, out.R = {out.nom.mR};
  if (risk.count("class"))
  {
    ClassMovedVariants(guard, cl, reading, table, calls, out.L, out.R);
    ClassEdgeVariants(guard, cl, reading, table, calls, out.L, out.R);
  }
  if (risk.count("kind"))
  {
    KindVariants(guard, cl, reading, table, calls, out.L, out.R);
  }
  if (risk.count("decomp") || risk.count("vjoin"))
  {
    const auto arms = DecompVariants(guard, cl, reading, table, calls, risk);
    out.L.insert(out.L.end(), arms.begin(), arms.end());
    out.R.insert(out.R.end(), arms.begin(), arms.end());
  }
  for (auto *v : {&out.L, &out.R})  // sorted(set(...))
  {
    std::sort(v->begin(), v->end());
    v->erase(std::unique(v->begin(), v->end()), v->end());
  }
  return out;
}

double EdgeKind(const Member &cl)
{
  double Lm = 0.0;  // max([L of the V / F sub-clusters] + [0.0])
  bool first = true;
  for (const auto &sb : cl.subs)
  {
    if (sb.kind == 'V' || sb.kind == 'F')
    {
      Lm = first ? sb.L : PyMax(Lm, sb.L), first = false;
    }
  }
  Lm = PyMax(Lm, 0.0);
  return PyMax(0.5, 0.25 + 0.5 * (Lm + 0.3 + 0.1 * Lm)) * kR;
}

std::array<double, 2> Split(const Guard &guard, double lo, double hi,
                            std::optional<double> hb, double aR, std::optional<double> ha,
                            double aL)
{
  double eL = hb ? PyMin(PyMax(*hb + aR, lo), hi) : lo;
  double eR = ha ? PyMax(PyMin(*ha - aL, hi), lo) : hi;
  if (hb && ha && guard.Cmp(S::kprov_532_45, *hb + aR, CmpOp::kGt, *ha - aL))
  {
    // overlapping arms are CUT in proportion from hull to hull (R11.A-6)
    const double xc = PyMin(PyMax(*hb + (*ha - *hb) * aR / (aR + aL), lo), hi);
    return {xc, xc};
  }
  if (guard.Cmp(S::kprov_535_7, eL, CmpOp::kGt, eR))
  {
    eL = eR = PyMin(eL, eR);
  }
  return {eL, eR};
}

namespace
{

// mesh_dependent's fillet radii rad (R) and F_rad [PRh:217-221]: radius_arc of each fillet
// (its arc_length_of called first, fillet by fillet), then R19H.A-2's ratio form of each
// (a second arc_length_of each) and _f_at_max (kind LR, prov_i:266-267) at the radius that
// is the minimum; none: 0.
std::pair<std::vector<double>, double> FilletRadii(const Guard &guard,
                                                   std::span<const SubCluster *const> subs,
                                                   const StatementCalls &calls)
{
  std::vector<double> rad, v, F;
  std::vector<const SubCluster *> fil;
  for (const auto *sb : subs)
  {
    if (sb->kind == 'F')
    {
      fil.push_back(sb);
      rad.push_back(RadiusArc(Radians(std::abs(sb->theta)), sb->L * kR, calls) / kR);
    }
  }
  for (std::size_t k = 0; k < fil.size(); k++)
  {
    v.push_back(-rad[k]);
    F.push_back(rad[k] * (1.0 / PyMax(calls.arc_length_of(fil[k]->L * kR), 1e-300) +
                          OrZero(fil[k]->F_theta) /
                              PyMax(Radians(std::abs(fil[k]->theta)), 1e-300)));
  }
  return {rad, rad.empty() ? 0.0 : FAtMax(guard, GuardKind::kLR, v, F)};
}

// Python's min(xs) of a non-empty list: the first of equals (folded from the left).
double PyMinOf(const std::vector<double> &xs)
{
  double m = xs.front();
  for (double x : xs)
  {
    m = PyMin(m, x);
  }
  return m;
}

// [R16] r_max(theta) [PRh:222-230]: with no fillet and two keys or more the chorded
// reading's equivalent radius (R16.B-4b) and its ratio form; the summed turning within the
// grid; the larger of its two neighbouring grid angles' bounds.
bool PerAngleScope(const Guard &guard, const ScopeLimit &lim,
                   std::span<const SubCluster *const> subs, double tot, double F_tot,
                   std::vector<double> rad, double F_rad)
{
  if (rad.empty() && subs.size() >= 2)
  {
    double bmax = subs[0]->b, amin = subs[0]->a;
    for (const auto *sb : subs)
    {
      bmax = PyMax(bmax, sb->b), amin = PyMin(amin, sb->a);
    }
    const double span = bmax - amin;
    rad = {span / PyMax(Radians(tot), 1e-9) / kR};
    F_rad = rad[0] * (1.0 / PyMax(span, 1e-300) + F_tot / PyMax(Radians(tot), 1e-9));
  }
  const auto &dg = lim.deg, &rm = lim.r_max_R;
  if (rad.empty() ||
      !(guard.Cmp(S::kprov_204_26, dg.front(), CmpOp::kLe, tot, std::nullopt, 0.0, F_tot) &&
        guard.Cmp(S::kprov_204_26b, tot, CmpOp::kLe, dg.back(), std::nullopt, 0.0, F_tot)))
  {
    return false;
  }
  // int(np.clip(searchsorted(...) - 1, 0, len(dg) - 2))
  const auto j = static_cast<std::ptrdiff_t>(guard.SearchSorted(
                     S::kprov_206_24, dg, tot, SearchSide::kRight, Operand(F_tot))[0]) -
                 1;
  const auto k = static_cast<std::size_t>(
      std::min(std::max(j, std::ptrdiff_t(0)), static_cast<std::ptrdiff_t>(dg.size()) - 2));
  return guard.Cmp(S::kprov_207_20, PyMinOf(rad), CmpOp::kLe, PyMax(rm[k], rm[k + 1]),
                   std::nullopt, 0.0, F_rad);
}

}  // namespace

bool MeshDependent(const Guard &guard, const Member &cl, const ArmTable &table,
                   const StatementCalls &calls)
{
  const auto &lim = table.scope_limit;
  std::vector<const SubCluster *> subs;
  std::vector<double> th, F;
  for (const auto &sb : cl.subs)
  {
    if (sb.kind == 'V' || sb.kind == 'F')
    {
      subs.push_back(&sb), th.push_back(sb.theta), F.push_back(OrZero(sb.F_theta));
    }
  }
  if (lim.form == ScopeLimit::Form::kNone || subs.empty())
  {
    return false;
  }
  std::vector<double> signs;  // the set of the signs: -0.0 and 0.0 one element (==)
  for (const auto *sb : subs)
  {
    const double v = guard.Sign(S::kprov_195_35, sb->theta, sb->F_theta);
    if (std::find(signs.begin(), signs.end(), v) == signs.end())
    {
      signs.push_back(v);
    }
  }
  if (signs.size() != 1)
  {
    return false;
  }
  // tot and F_tot: the one sum rule (sum19i of float(theta); of 'F or 0.0')
  const double tot = std::abs(Fsum(th));
  auto [rad, F_rad] = FilletRadii(guard, subs, calls);
  const double F_tot = Fsum(F);
  if (lim.form == ScopeLimit::Form::kPerAngle)
  {
    return PerAngleScope(guard, lim, subs, tot, F_tot, std::move(rad), F_rad);
  }
  // R19I-R31 Q5 (list item 28): the single form prov:208 is not of the pinned statement
  throw TableUnsupported("a scope limit without its angle field 'deg' (r_max(theta)): the "
                         "single form prov:208 is not of the pinned statement");
}

}  // namespace palace::identv2
