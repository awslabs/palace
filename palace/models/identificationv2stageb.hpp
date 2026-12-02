// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_STAGEB_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_STAGEB_HPP

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>
#include "models/identificationv2statement.hpp"

//
// STAGE B's INTERNAL HEADER (identification v2, package P2; worker B's own file by the
// supervisor's ruling of 2026-12-02): what stage B's units (identificationv2members.cpp,
// -cells.cpp, -windows.cpp, -read.cpp) hand each other. Standard headers only; included by
// those units and their tests alone (never by stage A's units or the shared files).
// TWO UNIT SETS, NEVER MIXED: THE WORKING VALUES below carry the pinned file's own units as
// [10ah:716-949] reads them (lengths in statement um, Theta in rad, L in um, cmax in deg);
// THE PUBLIC VALUES (SubCluster, Member of identificationv2statement.hpp) carry P3's (theta
// in deg, L in R). PublicKey is the one conversion from the first to the second.
//

namespace palace::identv2::stageb
{

// A WORKING SUB-CLUSTER (an entry of 'subs' [10ah:716-874]): its hull a, b (um; a loop's
// last component may be shifted by -T, [10ah:683-686]), kind 'F' (a concentration core or
// a fidelity-joined run of cores) or 'V' (a vertex group, its nodes idx), cmax (deg; inf
// for a vertex), jnear (S-JOIN), mnear (S-MERGE band) and F_cmax (PQ14; a vertex: 0, the
// file's sb.get('F_cmax', 0.0)); from the weights on: its node weights w and sub_keys'
// values Th (rad), L (um), mix, cen (um), strength = |Th| with their factors F_Th (PQ15 /
// PQ18) and F_mix (PQ17 / PQ18).
struct WorkSub
{
  double a = 0.0, b = 0.0, cmax = 0.0;
  char kind = 'F';
  bool jnear = false, mnear = false;
  double F_cmax = 0.0;
  std::vector<std::size_t> idx;
  std::vector<double> w;
  double Th = 0.0, L = 0.0, mix = 0.0, cen = 0.0, strength = 0.0;
  double F_Th = 0.0, F_mix = 0.0;
};

// THE ONE CONVERSION to the public key [10ah:878-880]: theta = np.degrees(Th), L = L / R,
// n_hull 1; every other field as it stands.
SubCluster PublicKey(const WorkSub &sb);

// numpy's array builders as the pinned file calls them, on binary64: np.linspace(lo, hi,
// num) (y_i = i x step + lo, step = (hi - lo) / (num - 1), the last = hi), np.arange(lo,
// hi, h) (a[0] = lo, a[1] = lo + h, a[i] = lo + i x (a[1] - a[0]); ceil((hi - lo) / h)
// values) and np.interp(x, xp, fp) (xp increasing; fp's ends outside; slope x (x - xp[j]) +
// fp[j]).
std::vector<double> Linspace(double lo, double hi, std::size_t num);
std::vector<double> NumpyArange(double lo, double hi, double h);
double Interp(double x, std::span<const double> xp, std::span<const double> fp);

// np.clip(x, lo, hi) of binary64 as numpy computes it [10ah:490, 1259]: min(max(x, lo), hi)
// with the first operand kept on a tie of zeros (np.clip(-0.0, 0, 1) = -0.0, measured) and
// a NaN kept; not the shared NumpyMaximum / NumpyMinimum (numpy's maximum / minimum of
// zeros).
double NumpyClip(double x, double lo, double hi);

// Python's built-in sum() of Python floats from its start 0 [10ah:933, 1141]:
// CPython 3.13's builtin_sum_impl (Python/bltinmodule.c, read at v3.13.12): 0 + the first
// value, then Neumaier's compensated sum, the compensation added at the end when it is
// finite and not zero. (Its items at 10ah:918 and 1141's |theta| are numpy scalars: a plain
// sum there.)
double PythonSum(std::span<const double> v);

// _LA, _LR [10ah:421-422]: the arc lengths La (um; 0 then np.geomspace(0.01, 12, 60) x R)
// and the fine reading L of a uniform arc of each (_fine_L_of_arc at 0.125 R
// [10ah:407-420], numpy's pairwise sums), computed once at first use.
struct ArcLengthTable
{
  std::array<double, 61> LA, LR;
};
const ArcLengthTable &ArcLengths();

// fillet_length(th, L, kpk) [10ah:432-441] with kpk = 0 (joint_on_arc False, design note
// 3.3): arc_length_of(L).
double FilletLength(double th, double L);

// fillet_atoms(c, th, L, kpk) [10ah:448-457] with kpk = 0: one atom (c, th) when the arc
// length is within 1e-6 um of 0 (site 10a:370:7), else 16 atoms th / 16 spread over it.
struct TurningAtoms
{
  std::vector<double> ts, tt;
};
TurningAtoms FilletAtoms(const Guard &guard, double c, double th, double L);

// sub_keys(s, T, closed, w, phi, p, a, b, (Fi, Fo)) [10ah:458-486]: Th (rad), L (um), mix,
// cen (um) and the factors F_Th (PQ15), F_mix (PQ17) of a sub-cluster of node weights w.
struct SubKeyValues
{
  double Th = 0.0, L = 0.0, mix = 0.0, cen = 0.0, F_Th = 0.0, F_mix = 0.0;
};
SubKeyValues SubKeys(const Guard &guard, std::span<const double> s, double T, bool closed,
                     std::span<const double> w, std::span<const double> phi,
                     const StatementDefaults &p, double a, double b,
                     std::span<const double> Fi, std::span<const double> Fo);

// cell_groups(s, T, closed, g, Phi, phi, p, FPhi, (Fi, Fo)) [10ah:1056-1072]
// (identificationv2cells.cpp): the compact node groups (lo, hi) of the cell rule and the
// hulls of every component of {sign x Phi_V >= PHI_NOISE}, both signs, + first.
struct CellGroupHulls
{
  std::vector<std::array<double, 2>> groups, hulls;
};
CellGroupHulls CellGroups(const Guard &guard, std::span<const double> s, double T,
                          bool closed, std::span<const double> g,
                          std::span<const double> Phi, std::span<const double> phi,
                          const StatementDefaults &p, std::span<const double> FPhi,
                          std::span<const double> Fi, std::span<const double> Fo);

// node_cells(s, c, T, closed, isV, chain_g, hulls, cap) [10ah:1074-1098]: (wl, wr) per
// node.
std::array<std::vector<double>, 2> NodeCells(const Guard &guard, std::span<const double> s,
                                             std::span<const double> c, double T,
                                             bool closed, std::span<const std::uint8_t> isV,
                                             std::span<const std::array<double, 2>> groups,
                                             std::span<const std::array<double, 2>> hulls,
                                             double cap);

// SectionDensity(s, phi, own, ext, h, closed, T, mode='cut', cw=cw).__init__
// [10ah:1189-1225]: the 'cut' parts of the section stretches of ext, each own node's kernel
// cut at its stretch's ends and renormalised; own_total the stretches' own turning.
SectionDensityReading SectionDensityCut(const Guard &guard, std::span<const double> s,
                                        std::span<const double> phi,
                                        std::span<const std::uint8_t> own,
                                        std::span<const std::array<double, 2>> ext,
                                        double h, bool closed, double T,
                                        const std::array<std::vector<double>, 2> &cw);

// res['ks'](q): SectionDensity.__call__ [10ah:1226-1234] (sites 10a:1105:23, 1106:28,
// 1106:40), or for a loop with no member the periodic HatSum(s, periodic_a, h) of
// [10ah:925-927].
std::vector<double> SectionDensityAt(const Guard &guard, const SectionDensityReading &ks,
                                     std::span<const double> s, double h, bool closed,
                                     double T, std::span<const double> q);

// THE MEMBER PASS of classify_chain [10ah:716-874] (identificationv2members.cpp): the
// fidelity join, the weights and keys, the compound pass, the closing rule, the S-MERGE
// band, all_loop, the owned extents (ext, open_end), the cells cw and each member's cell
// fractions (f, cen), the keys re-read on the owned cells, wsum.
struct MemberPassResult
{
  std::vector<std::vector<WorkSub>> comps;
  std::vector<std::array<double, 2>> ext;
  std::vector<std::uint8_t> open_end;
  std::array<std::vector<double>, 2> cw;
  std::vector<CellFraction> fr;
  std::vector<double> wsum;
  int n_closing = 0;
  bool all_loop = false;
};
MemberPassResult MemberPass(const Guard &guard, const ReadingAtoms &atoms,
                            const StatementDefaults &p);

// ga(gr), gb(gr) [10ah:773-777]: a member's hull, the first smallest a and the first
// largest b of its subs (Python's min and max).
double HullA(const std::vector<WorkSub> &gr);
double HullB(const std::vector<WorkSub> &gr);

}  // namespace palace::identv2::stageb

#endif  // PALACE_MODELS_IDENTIFICATION_V2_STAGEB_HPP
