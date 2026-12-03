// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2: THE STATEMENT'S DUMP (design note 9.1; ruling P2-R5 (b)):
// the arrays of the class statement's readings on a mesh, per chain in ChainSet's order.

#include <algorithm>
#include <cmath>
#include <cstring>
#include <mfem.hpp>
#include <nlohmann/json.hpp>
#include "models/identificationv2.hpp"
#include "models/identificationv2statement.hpp"
#include "utils/npyarray.hpp"

namespace palace::identv2
{

namespace
{

// Member m's sub-cluster kinds, in order ('V' / 'F').
void AppendKinds(const Member &m, StatementDump &dump)
{
  for (const auto &key : m.subs)
  {
    dump.member_kind.push_back(std::int8_t(key.kind));
  }
  dump.member_kinds.push_back(std::int64_t(dump.member_kind.size()));
}

// The reason code of a member: why's index in kSeamBits + 1, 0 none.
std::int8_t ReasonCode(const std::string &why)
{
  for (std::size_t j = 0; j < kSeamBits.size(); j++)
  {
    if (why == kSeamBits[j].name)
    {
      return std::int8_t(j + 1);
    }
  }
  MFEM_VERIFY(why.empty(), "IDENTIFICATION v2: no seam named '" << why << "'");
  return 0;
}

// One chain's members: a, b, ts / tt (CSR), band, kinds, cls, reason.
void AppendMembers(const ChainReading &reading, StatementDump &dump)
{
  for (const auto &m : reading.clusters)
  {
    MFEM_VERIFY(m.ts.size() == m.tt.size(),
                "IDENTIFICATION v2: a member's template atoms ts and tt differ in length");
    dump.member_a.push_back(m.a);
    dump.member_b.push_back(m.b);
    dump.member_ts.insert(dump.member_ts.end(), m.ts.begin(), m.ts.end());
    dump.member_tt.insert(dump.member_tt.end(), m.tt.begin(), m.tt.end());
    dump.member_t.push_back(std::int64_t(dump.member_ts.size()));
    dump.member_band.push_back(!m.near.empty() || m.mnear);
    AppendKinds(m, dump);
    dump.member_cls.push_back(std::uint8_t(m.cls));
    dump.member_reason.push_back(ReasonCode(m.why));
  }
}

// One chain's points: s, xyz and Read's fields, each of the points' count.
void AppendPoints(const StatementDumpPoints &p, StatementDump &dump)
{
  const auto &r = p.reading;
  const std::size_t n = p.s.size();
  MFEM_VERIFY(
      p.xyz.size() == 3 * n && r.code.size() == n && r.theta.size() == n &&
          r.L.size() == n && r.nsub.size() == n && r.kR.size() == n && r.band.size() == n &&
          r.mask.size() == n && r.coarse.size() == n && r.poly.size() == n &&
          r.tail.size() == n && r.tail_cls.size() == n,
      "IDENTIFICATION v2: a chain's dumped points and their reading differ in count");
  auto append = [](auto &to, const auto &from)
  { to.insert(to.end(), from.begin(), from.end()); };
  append(dump.s, p.s);
  append(dump.xyz, p.xyz);
  append(dump.code, r.code);
  append(dump.theta, r.theta);
  append(dump.L, r.L);
  append(dump.nsub, r.nsub);
  append(dump.kR, r.kR);
  append(dump.band, r.band);
  append(dump.mask, r.mask);
  append(dump.coarse, r.coarse);
  append(dump.poly, r.poly);
  append(dump.tail, r.tail);
  for (auto t : r.tail_cls)
  {
    dump.tail_cls.push_back(std::int8_t(t));
  }
}

// One array as a .npy file: the values' bytes as they are (a little-endian host) under
// NumPy's own header (palace::npy).
template <typename T>
std::string Npy(const char *descr, std::vector<std::size_t> shape, const std::vector<T> &v)
{
  npy::NpyArray array{descr, false, std::move(shape),
                      std::string(v.size() * sizeof(T), '\0')};
  if (!v.empty())
  {
    std::memcpy(array.data.data(), v.data(), array.data.size());
  }
  return npy::FormatNpy(array);
}

// One field of every fold reading, in the decision's order.
template <typename T, typename F>
std::vector<T> FoldColumn(const FoldDecision &folds, F &&field)
{
  std::vector<T> out;
  for (const auto &e : folds.edges)
  {
    out.push_back(static_cast<T>(field(e)));
  }
  return out;
}

// The kept polyline's point (nondimensional) at reading arclength s (ks: the kept nodes'
// arclengths, statement um, in the chain's frame): KeptPositionAt's segment and fraction,
// linearly; at fraction 1 the kept node itself.
Point3 KeptPointAt(const EdgeClassification &c, const EdgeChain &ch,
                   const ChainFrame &frame, std::span<const double> ks, double scale,
                   double s)
{
  const std::size_t n = ks.size();
  auto at = [&](std::size_t i) -> const Point3 & { return c.node[ch.node[ch.kept[i]]]; };
  if (n < 2)
  {
    return n ? at(0) : Point3{0.0, 0.0, 0.0};
  }
  const KeptPosition k =
      KeptPositionAt(ks, ch.loop, KeptPolylineLength(c, ch, frame, ks, scale), s);
  const double t = k.fraction;
  const Point3 &a = at(k.segment), &b = at((k.segment + 1) % n);
  if (t == 1.0)
  {
    return b;  // a kept node itself, exactly
  }
  return {a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1]), a[2] + t * (b[2] - a[2])};
}

}  // namespace

KeptPosition KeptPositionAt(std::span<const double> kept_s, bool loop, double T, double s)
{
  const std::size_t n = kept_s.size();
  if (n < 2)
  {
    return {};
  }
  if (loop)
  {
    s -= T * std::floor(s / T);
  }
  std::size_t j = std::upper_bound(kept_s.begin(), kept_s.end(), s) - kept_s.begin();
  j = std::min(j == 0 ? std::size_t(0) : j - 1, loop ? n - 1 : n - 2);
  const double lo = kept_s[j], hi = (j + 1 < n) ? kept_s[j + 1] : T;
  return {j, (hi > lo) ? std::clamp((s - lo) / (hi - lo), 0.0, 1.0) : 0.0};
}

double KeptPolylineLength(const EdgeClassification &c, const EdgeChain &ch,
                          const ChainFrame &frame, std::span<const double> kept_s,
                          double scale)
{
  const std::size_t n = kept_s.size();
  double T = n ? kept_s[n - 1] : 0.0;
  if (ch.loop && n >= 2)
  {
    const auto along = [&](const Point3 &p, const std::array<double, 3> &e)
    { return (p[0] * e[0] + p[1] * e[1] + p[2] * e[2]) * scale; };
    const Point3 &a = c.node[ch.node[ch.kept[n - 1]]], &b = c.node[ch.node[ch.kept[0]]];
    T += frame.z_plane ? ChordNorm(scale * (b[0] - a[0]), scale * (b[1] - a[1]))
                       : ChordNorm(along(b, frame.e1) - along(a, frame.e1),
                                   along(b, frame.e2) - along(a, frame.e2));
  }
  return T;
}

StatementDump StatementDumpArrays(const StatementStageResult &stage,
                                  std::span<const StatementDumpPoints> points)
{
  MFEM_VERIFY(points.size() == stage.chains.size(),
              "IDENTIFICATION v2: the dump needs the points of every chain read");
  StatementDump dump;
  dump.chain_points = {0};
  dump.chain_members = {0};
  dump.member_t = {0};
  dump.member_kinds = {0};
  for (std::size_t k = 0; k < points.size(); k++)
  {
    AppendPoints(points[k], dump);
    dump.chain_points.push_back(std::int64_t(dump.s.size()));
    AppendMembers(stage.chains[k].reading, dump);
    dump.chain_members.push_back(std::int64_t(dump.member_a.size()));
  }
  return dump;
}

std::vector<StatementDumpPoints> StatementDumpPointsOf(const StatementStageResult &stage,
                                                       const EdgeClassification &c,
                                                       const ChainSet &chains,
                                                       double length_scale)
{
  const Guard guard(stage.X);
  std::vector<StatementDumpPoints> points(stage.chains.size());
  for (std::size_t k = 0; k < stage.chains.size(); k++)
  {
    const StatementChainResult &res = stage.chains[k];
    if (!res.frame.planar)
    {
      continue;  // not read (ruling P2-R27 (2))
    }
    StatementDumpPoints &p = points[k];
    p.s = res.kept_s;
    for (const auto &m : res.reading.clusters)
    {
      p.s.insert(p.s.end(), {m.a, m.b});
    }
    for (const double s : p.s)
    {
      const Point3 x =
          KeptPointAt(c, chains.chains[res.chain], res.frame, res.kept_s, stage.scale, s);
      p.xyz.insert(p.xyz.end(),
                   {x[0] * length_scale, x[1] * length_scale, x[2] * length_scale});
    }
    p.reading = Read(guard, res.reading, p.s);
  }
  return points;
}

std::map<std::string, std::string> StatementDumpFiles(const StatementDump &d,
                                                      const FoldDecision &folds,
                                                      const std::string &fold_perimeter)
{
  const std::size_t N = d.s.size(), M = d.member_a.size(), E = folds.edges.size();
  std::map<std::string, std::string> f;
  f["statement_chain_points.npy"] = Npy("<i8", {d.chain_points.size()}, d.chain_points);
  f["statement_chain_members.npy"] = Npy("<i8", {d.chain_members.size()}, d.chain_members);
  f["statement_s.npy"] = Npy("<f8", {N}, d.s);
  f["statement_xyz.npy"] = Npy("<f8", {N, 3}, d.xyz);
  f["statement_code.npy"] = Npy("|i1", {N}, d.code);
  f["statement_theta.npy"] = Npy("<f8", {N}, d.theta);
  f["statement_L.npy"] = Npy("<f8", {N}, d.L);
  f["statement_nsub.npy"] = Npy("<i4", {N}, d.nsub);
  f["statement_kR.npy"] = Npy("<f8", {N}, d.kR);
  f["statement_band.npy"] = Npy("|b1", {N}, d.band);
  f["statement_mask.npy"] = Npy("<u4", {N}, d.mask);
  f["statement_coarse.npy"] = Npy("|b1", {N}, d.coarse);
  f["statement_poly.npy"] = Npy("|b1", {N}, d.poly);
  f["statement_tail.npy"] = Npy("|b1", {N}, d.tail);
  f["statement_tail_cls.npy"] = Npy("|i1", {N}, d.tail_cls);
  f["statement_member_a.npy"] = Npy("<f8", {M}, d.member_a);
  f["statement_member_b.npy"] = Npy("<f8", {M}, d.member_b);
  f["statement_member_t.npy"] = Npy("<i8", {d.member_t.size()}, d.member_t);
  f["statement_member_ts.npy"] = Npy("<f8", {d.member_ts.size()}, d.member_ts);
  f["statement_member_tt.npy"] = Npy("<f8", {d.member_tt.size()}, d.member_tt);
  f["statement_member_band.npy"] = Npy("|b1", {M}, d.member_band);
  f["statement_member_kinds.npy"] = Npy("<i8", {d.member_kinds.size()}, d.member_kinds);
  f["statement_member_kind.npy"] = Npy("|S1", {d.member_kind.size()}, d.member_kind);
  f["statement_member_cls.npy"] = Npy("|u1", {M}, d.member_cls);
  f["statement_member_reason.npy"] = Npy("|i1", {M}, d.member_reason);
  const auto edge = FoldColumn<std::int64_t>(folds, [](const auto &e) { return e.edge; });
  f["fold_edge.npy"] = Npy("<i8", {E}, edge);
  f["fold_diel.npy"] = Npy(
      "|b1", {E}, FoldColumn<std::uint8_t>(folds, [](const auto &e) { return e.diel; }));
  f["fold_answer.npy"] = Npy(
      "|i1", {E}, FoldColumn<std::int8_t>(folds, [](const auto &e) { return e.answer; }));
  f["fold_code_at_M.npy"] =
      Npy("|i1", {E},
          FoldColumn<std::int8_t>(folds, [](const auto &e) { return e.code_at_M; }));
  f["fold_kept_length.npy"] = Npy(
      "<f8", {E}, FoldColumn<double>(folds, [](const auto &e) { return e.kept_length; }));
  f["fold_branch_tie.npy"] =
      Npy("|b1", {E},
          FoldColumn<std::uint8_t>(folds, [](const auto &e) { return e.branch_tie; }));
  f["fold_walks.npy"] = Npy(
      "<i4", {E}, FoldColumn<std::int32_t>(folds, [](const auto &e) { return e.walks; }));
  f["fold_tie_bound.npy"] =
      Npy("|b1", {E},
          FoldColumn<std::uint8_t>(folds, [](const auto &e) { return e.tie_bound; }));
  f["fold_kind.npy"] =
      Npy("|i1", {E}, FoldColumn<std::int8_t>(folds, [](const auto &e) { return e.kind; }));
  f["fold_after.npy"] = Npy(
      "|i1", {E}, FoldColumn<std::int8_t>(folds, [](const auto &e) { return e.after; }));
  f["fold_perimeter.json"] = fold_perimeter;
  MFEM_VERIFY(f.size() == kStatementDumpFileNames.size() &&
                  std::all_of(kStatementDumpFileNames.begin(),
                              kStatementDumpFileNames.end(), [&](std::string_view name)
                              { return f.count(std::string(name)); }),
              "IDENTIFICATION v2: the statement's dump files are not its list's");
  return f;
}

std::string FoldPerimeterFile(const FoldDecision &folds, const EdgeClassification &c,
                              const ChainSet &chains, double X, double R,
                              double length_scale)
{
  const FoldPerimeter &p = folds.perimeter;
  const double k = length_scale;
  nlohmann::json t;  // P1's perimeter.json, field for field (identificationv2mesh.cpp)
  t["Lengths"] = {{"S", k * p.s},
                  {"P", k * p.p},
                  {"C", k * p.c},
                  {"F", k * p.f},
                  {"F_box", k * p.f_box},
                  {"W", k * p.w},
                  {"UNDECIDED", k * p.undecided},
                  {"Gamma", k * p.gamma},
                  {"MetalEdges", k * p.metal},
                  {"Unclassified", k * p.unclassified},
                  {"DIEL", k * p.diel},
                  {"DIEL-UNDECIDED", k * p.diel_undecided}};
  t["LengthUnit"] = "mesh";
  t["MeshLengthRelativeScale"] = k;
  t["Triangles"] = {{"Merged", c.merged},
                    {"MergedOfDifferentAttributes", c.merged_different_attribute},
                    {"EdgesOfDifferentAttributes", c.edge_attribute_differs}};
  t["Chains"] = {{"Chains", chains.chains.size()},
                 {"Loops", chains.loops},
                 {"EndEnds", chains.end_ends},
                 {"JunctionEnds", chains.junction_ends},
                 {"RawNodes", chains.raw_nodes},
                 {"KeptNodes", chains.kept_nodes},
                 {"MetalSideNodes", chains.metal_side_nodes}};
  t["Nondimensional"] = {{"X", X}, {"R", R}, {"Tolerance", FilterTolerance(X, R)}};
  return t.dump(2) + "\n";
}

}  // namespace palace::identv2
