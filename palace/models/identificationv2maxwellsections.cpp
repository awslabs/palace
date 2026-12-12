// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2maxwellsections.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <limits>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <mfem.hpp>
#include "models/identificationv2library.hpp"
#include "models/identificationv2maxwellruncheck.hpp"
#include "models/identificationv2maxwellserving.hpp"
#include "models/identificationv2problems.hpp"
#include "utils/communication.hpp"

namespace palace::identv2
{

namespace
{

// The integral of a piece's interpolant of g over [a, b] (inside its [t0, t1]): mfem's
// Gauss rule on the segment, exact to the interpolant's degree.
double PieceIntegral(const PieceValues &p, double a, double b)
{
  const int degree = std::max(static_cast<int>(p.values.size()) - 1, 1);
  const auto &rule = mfem::IntRules.Get(mfem::Geometry::SEGMENT, degree);
  double sum = 0.0;
  for (int q = 0; q < rule.GetNPoints(); q++)
  {
    const auto &ip = rule.IntPoint(q);
    sum += ip.weight * InterpolatePiece(p.values, p.t0, p.t1, a + ip.x * (b - a));
  }
  return sum * (b - a);
}

}  // namespace

SectionWallPotentials MaxwellWallPotentials(std::span<const WallSubSegment> subs,
                                            std::span<const double> lengths,
                                            std::span<const int> group,
                                            std::vector<std::vector<PieceValues>> &wall,
                                            std::span<const WallPoint> points)
{
  const std::size_t U = subs.size(), n = group.size();
  if (lengths.size() != U || wall.size() != U ||
      std::any_of(points.begin(), points.end(),
                  [U](const WallPoint &x) { return x.sub >= U; }))
  {
    throw std::invalid_argument("MaxwellWallPotentials: one length and one piece list a "
                                "sub-segment, and points on them");
  }
  SectionWallPotentials out;
  out.knot.assign(n, std::numeric_limits<double>::quiet_NaN());
  out.point.assign(points.size(), std::numeric_limits<double>::quiet_NaN());
  std::size_t start = U;
  for (std::size_t u = 0; u < U && start == U; u++)
  {
    start = (group[subs[u].first] >= 0) ? u : U;
  }
  if (start == U)
  {
    return out;
  }
  out.anchored = true;
  // Once around from the start: per sub-segment its arc and phi at t = 0, per piece phi at
  // its t0; the misclosure phi at the end.
  std::vector<double> arc(U, 0.0), at_start(U, 0.0);
  std::vector<std::vector<double>> before(U);
  double phi = 0.0, L = 0.0;
  for (std::size_t step = 0; step < U; step++)
  {
    const std::size_t u = (start + step) % U;
    arc[u] = L;
    at_start[u] = phi;
    L += lengths[u];
    for (const auto &p : wall[u])
    {
      before[u].push_back(phi);
      phi -= PieceIntegral(p, p.t0, p.t1);
    }
  }
  out.misclosure = phi;
  // The length the pieces leave uncovered (um; a gap below the clip bar adds nothing to
  // the integral: M1 MINOR-6 carries it into the run's row).
  for (std::size_t u = 0; u < U; u++)
  {
    double covered = 0.0;
    for (const auto &p : wall[u])
    {
      covered += p.t1 - p.t0;
    }
    out.uncovered += lengths[u] * std::max(0.0, 1.0 - covered);
  }
  const auto spread = [&](std::size_t u, double t)
  { return out.misclosure * (arc[u] + t * lengths[u]) / L; };
  // The contact knots (a sub-segment's last knot is the next one's first) and the points:
  // phi from the piece holding it, else the value after the pieces before it (a gap adds
  // nothing).
  const auto phi_at = [&](std::size_t u, double t)
  {
    double v = at_start[u];
    for (std::size_t q = 0; q < wall[u].size() && t >= wall[u][q].t0; q++)
    {
      const auto &p = wall[u][q];
      v = before[u][q] - PieceIntegral(p, p.t0, std::min(t, p.t1));
      if (t <= p.t1)
      {
        break;
      }
    }
    return v - spread(u, t);
  };
  for (std::size_t u = 0; u < U; u++)
  {
    const auto &sub = subs[u];
    for (std::size_t l = 0; l < sub.segments; l++)
    {
      const std::size_t i = (sub.first + l) % n;
      out.knot[i] = (group[i] < 0) ? out.knot[i] : phi_at(u, sub.t[l]);
    }
  }
  for (std::size_t e = 0; e < points.size(); e++)
  {
    out.point[e] = phi_at(points[e].sub, points[e].t);
  }
  // The pieces' values made phi at their parameters.
  for (std::size_t u = 0; u < U; u++)
  {
    for (std::size_t q = 0; q < wall[u].size(); q++)
    {
      auto &p = wall[u][q];
      const auto t = PieceParameters(p.t0, p.t1, static_cast<int>(p.values.size()) - 1);
      std::vector<double> v(t.size());
      for (std::size_t j = 0; j < t.size(); j++)
      {
        v[j] = before[u][q] - PieceIntegral(p, p.t0, t[j]) - spread(u, t[j]);
      }
      p.values = std::move(v);
    }
  }
  return out;
}

std::vector<SectionFoot> SectionFeet(const SectionProblem &p,
                                     std::span<const std::vector<int>> smp_groups,
                                     std::span<const ContactRun> runs,
                                     std::span<const double> xy, std::span<const int> group,
                                     double t_um)
{
  std::vector<SectionFoot> feet;
  const auto subs = WallSubSegments(xy, group);
  for (std::size_t k = 0; k < smp_groups.size(); k++)
  {
    const auto &ids = smp_groups[k];
    double widest = 0.0;  // the point's guarantee: an interval wider than 2 t
    int wj = -1;          // the widest's sheet and index (ties: own sheet, smallest x0)
    std::size_t wi = 0;
    for (int j = 0; j < 2; j++)
    {
      for (std::size_t i = 0; (j == 0 || p.facing) && i < p.x0[j].size(); i++)
      {
        const bool of = std::find(ids.begin(), ids.end(), p.group[j].at(i)) != ids.end();
        const double w = p.x1[j][i] - p.x0[j][i];
        if (of &&
            (wj < 0 || w > widest || (w == widest && j == wj && p.x0[j][i] < p.x0[wj][wi])))
        {
          widest = std::max(w, 0.0), wj = j, wi = i;
        }
      }
    }
    const auto point = SectionGroupFramePoints(p, smp_groups.subspan(k, 1), t_um);
    if (std::any_of(runs.begin(), runs.end(), [k](const ContactRun &r)
                    { return r.readable && r.group == static_cast<int>(k); }) ||
        !(widest > 2.0 * t_um) || !point)
    {
      continue;
    }
    SectionFoot foot;
    // WM-R72 (A): the point of the widest interval, from the wiring's list of a point at
    // every interval read (B-M1): the one on the widest's sheet that lies inside it.
    const double wy = (wj == 0) ? 0.0 : p.g;
    const auto at = std::find_if(
        point->front().begin(), point->front().end(), [&](const std::array<double, 2> &q)
        { return q[1] == wy && q[0] >= p.x0[wj][wi] && q[0] <= p.x1[wj][wi]; });
    if (at == point->front().end())
    {
      throw std::logic_error("FOOT: no point of a section group's widest interval");
    }
    foot.group = static_cast<int>(k), foot.point = *at;
    const double y = foot.point[1], g = p.facing ? p.g : 1.0;  // toward the other sheet
    foot.side = (y == 0.0) ? (g > 0.0 ? 1.0 : -1.0) : (g > 0.0 ? -1.0 : 1.0);
    for (const double x : {p.a, -p.a})  // the first sub-segment holding (x, y)
    {
      for (std::size_t u = 0; u < subs.size(); u++)
      {
        const std::size_t i0 = subs[u].first,
                          i1 = (subs[u].first + subs[u].segments) % group.size();
        const double dx = xy[2 * i1] - xy[2 * i0], dy = xy[2 * i1 + 1] - xy[2 * i0 + 1],
                     L = std::hypot(dx, dy), rx = x - xy[2 * i0], ry = y - xy[2 * i0 + 1];
        const double t = (rx * dx + ry * dy) / (L * L), e = kSectionFootOnWallUm / L;
        if (std::abs(rx * dy - ry * dx) / L <= kSectionFootOnWallUm && t >= -e &&
            t <= 1.0 + e)
        {
          foot.starts.push_back({x, y}), foot.at.push_back({u, std::clamp(t, 0.0, 1.0)});
          break;
        }
      }
    }
    if (!foot.starts.empty())
    {
      feet.push_back(std::move(foot));
    }
  }
  return feet;
}

namespace
{

// One station's read of one part (the integrand's station member): the group potentials
// (WM-R12 (2): its readable contact runs), the departures and spreads into `groups` and
// `rd`; CONDUCTORS where it cannot be served. `feet` the build's (SectionFeet) and `paths`
// this part's values of their paths (WM-R33).
void ReadStationPart(const SectionWallPotentials &w,
                     const std::vector<std::vector<PieceValues>> &wall,
                     std::span<const ContactRun> runs, std::size_t part,
                     GroupPotentials &groups, MaxwellStationRead &rd,
                     std::span<const SectionFoot> feet,
                     const std::vector<std::vector<double>> &paths)
{
  const std::size_t G = groups.potential.size();
  bool finite = w.anchored;
  groups.potential = ReadableGroupPotentials(runs, w.knot, static_cast<int>(G));
  std::vector<char> footed(G, 0);
  for (std::size_t f = 0; f < feet.size() && f < paths.size(); f++)  // V_k: their mean
  {
    const auto k = static_cast<std::size_t>(feet[f].group);
    const double sum = std::accumulate(paths[f].begin(), paths[f].end(), 0.0);
    groups.potential.at(k) = sum / static_cast<double>(paths[f].size());
    footed[k] = 1;
  }
  rd.paths[part] = paths;
  std::uint8_t defect = w.anchored ? 0 : kReadNotAnchored;
  for (std::size_t k = 0; k < G; k++)
  {
    const bool read =
        footed[k] || std::any_of(runs.begin(), runs.end(), [k](const ContactRun &r)
                                 { return r.readable && r.group == static_cast<int>(k); });
    defect = (defect == 0 && !read) ? kReadNoReadableRun : defect;
    finite = finite && std::isfinite(groups.potential[k]);  // no readable run: NaN
  }
  auto &dep = rd.departure[part];
  auto &on = rd.on_plane[part];
  on.clear();
  dep = {0.0, 0.0}, rd.knots[part] = 0;
  for (const auto &run : runs)  // the readable runs alone: a sliver is not read
  {
    const std::size_t k = static_cast<std::size_t>(run.group);
    for (std::size_t c = 0; run.readable && c < run.knots.size(); c++)  // information
    {
      const double d = w.knot[static_cast<std::size_t>(run.knots[c])] - groups.potential[k];
      dep = (rd.knots[part]++ == 0)
                ? std::array<double, 2>{d, d}
                : std::array<double, 2>{std::min(dep[0], d), std::max(dep[1], d)};
      finite = finite && std::isfinite(d);
    }
    // THE READING ON THE SHEET-PLANE KNOTS ONLY (WM-R25 Q1 (A)): at the run's knots on its
    // sheet's plane (WM-R14 Q2), never along the stored film's thickness, where the device
    // has no metal.
    for (std::size_t c = 0; run.readable && c < run.reading.size(); c++)
    {
      on.push_back(w.knot[static_cast<std::size_t>(run.reading[c])] - groups.potential[k]);
      groups.spread[k] = std::max(groups.spread[k], std::abs(on.back()));
    }
  }
  // The wall's phi - V_0 at its pieces' parameters, in order (the contact check's scale).
  std::vector<double> off;
  for (std::size_t u = 0; finite && G > 0 && u < wall.size(); u++)
  {
    for (const auto &p : wall[u])
    {
      for (const double v : p.values)
      {
        off.push_back(v - groups.potential[0]);
      }
    }
  }
  groups.conductors = !finite;
  rd.defect =
      (finite || rd.defect != 0) ? rd.defect : (defect != 0 ? defect : kReadNotFinite);
  rd.anchored = rd.anchored && w.anchored;
  rd.potential[part] = groups.potential;
  rd.spread[part] = groups.spread;
  rd.misclosure[part] = w.misclosure;
  rd.uncovered = std::max(rd.uncovered, w.uncovered);
  if (part == 0)
  {
    rd.knot = w.knot, rd.wall = std::move(off);
  }
  if (part == 1 && finite)
  {
    if (rd.knots[0] != rd.knots[1] || rd.on_plane[0].size() != on.size() ||
        rd.potential[0].size() != G || (!rd.wall.empty() && rd.wall.size() != off.size()))
    {
      throw std::logic_error("a Maxwell station's parts read different walls");
    }
    for (std::size_t c = 0; c < on.size(); c++)
    {
      rd.reading = std::max(rd.reading, std::hypot(rd.on_plane[0][c], on[c]));
    }
    // The groups' phase-free spread (M1 MINOR-2), both parts': each group's largest
    // |phi_c - V_k| on its readable runs' sheet-plane knots (the reading's terms).
    std::vector<double> modulus(G, 0.0);
    std::size_t c = 0;
    for (const auto &run : runs)
    {
      for (std::size_t j = 0; run.readable && j < run.reading.size(); j++, c++)
      {
        auto &m = modulus.at(static_cast<std::size_t>(run.group));
        m = std::max(m, std::hypot(rd.on_plane[0][c], on[c]));
      }
    }
    rd.spread[0] = modulus, rd.spread[1] = std::move(modulus);
    for (std::size_t k = 1; k < G; k++)
    {
      rd.amplitude =
          std::max(rd.amplitude, std::hypot(rd.potential[0][k] - rd.potential[0][0],
                                            groups.potential[k] - groups.potential[0]));
    }
    // THE CONTACT CHECK (WM-R12 (3)): the readable runs' means against V_k over the wall's
    // largest modulus of phi - V_0.
    double scale = 0.0;
    for (std::size_t i = 0; i < rd.wall.size(); i++)
    {
      scale = std::max(scale, std::hypot(rd.wall[i], off[i]));
    }
    const std::vector<double> phi[2] = {rd.knot, w.knot},
                              V[2] = {rd.potential[0], groups.potential};
    rd.contact = ContactRunDeparture(runs, phi, V, scale);
    rd.contact_scale = scale;
    // THE FEET'S TWO PATHS (WM-R33): their difference is the field's loop across the cell
    // on the sheet's plane.
    for (std::size_t f = 0; scale > 0.0 && f < paths.size(); f++)
    {
      const auto &re = rd.paths[0].at(f), &im = paths[f];
      if (re.size() == 2 && im.size() == 2)
      {
        const double d = std::hypot(re[0] - re[1], im[0] - im[1]) / scale;
        rd.foot_at = (d >= rd.foot) ? static_cast<std::int32_t>(f) : rd.foot_at;
        rd.foot = std::max(rd.foot, d);
      }
    }
  }
  if (part == 1)
  {
    rd.knot.clear(), rd.wall.clear();
    rd.knot.shrink_to_fit(), rd.wall.shrink_to_fit();
    for (auto &v : rd.on_plane)  // M1 MAJOR-1: the reading is formed; nothing reads them
    {
      std::vector<double>().swap(v);
    }
  }
}

// A run's row at whole field f (WM-R23 (A)): its run, build and stretch as applied.
MaxwellRunCheck RunCheckOf(const StretchApplication &app,
                           const std::vector<SectionStretch> &stretches, std::size_t f)
{
  const auto &s = stretches.at(app.stretch);
  MaxwellRunCheck x;
  x.field = static_cast<std::int32_t>(f), x.run = s.owner, x.build = s.build;
  x.polyline = s.polyline, x.xi0 = s.xi0, x.xi1 = s.xi1;
  return x;
}

// A served build's contact runs and feet into `state` for its stretch's places not read
// (WR-R54; WM-R37: a run at such a place is not read: its knots would be read off the
// device's metal), formed once a key (where a station of it is first placed or read);
// nothing kept where they throw.
void FormSectionReads(MaxwellSectionState &state, const StoredBuild &build,
                      std::uint8_t places)
{
  const SectionReadKey key{build.row.name, places};
  if (state.runs.count(key) > 0)
  {
    return;
  }
  SectionProblem p;
  if (const auto refused = ReadSmpSectionProblem(build.entry.at("smp"), p))
  {
    throw std::logic_error("CONTACT-RUN: the section " + build.row.name +
                           "'s SMP is refused: " + refused->check);
  }
  // The SMP's group ids of each wall group: the entry's rep_conductors (the schema).
  const auto smp_groups =
      build.entry.at("rep_conductors").get<std::vector<std::vector<int>>>();
  auto runs =
      SectionContactRuns(build.stored.X, build.stored.group, p, smp_groups, state.t_um);
  std::set<int> had, kept;  // the groups with a readable run before and after
  double taken = 0.0;
  std::erase_if(runs,
                [&](const ContactRun &r)
                {
                  const bool off = r.readable && r.sheet >= 0 &&
                                   ((places >> ContactPlaceBit(r.sheet, r.side)) & 1) != 0;
                  if (r.readable)
                  {
                    had.insert(r.group);
                  }
                  if (r.readable && !off)
                  {
                    kept.insert(r.group);
                  }
                  taken += off ? 1.0 : 0.0;
                  return off;  // a sliver stays: it is not read either way
                });
  state.masked[key] = {taken, static_cast<double>(had.size() - kept.size())};
  state.feet[key] =
      SectionFeet(p, smp_groups, runs, build.stored.X, build.stored.group, state.t_um);
  state.runs.emplace(key, std::move(runs));
}

// THE PIECE VALUES OF EVERY FIELD AT ONCE (SectionIntegrand::pieces). mfem's
// GetVectorValue(cell, ip, E) on a local cell of a vector-valued element is the cell's dofs
// (GetElementVDofs, GetSubVector, InvTransformPrimal), CalcVShape at the point and
// MultTranspose: fields on one space share the cell's element and the points, so the dofs
// are taken once a field and the shapes once a point, each field's E is the same product of
// the same numbers, and its value the same sum as `piece`'s. Fields on more than one space,
// a cell that is not a local element and a scalar element: `piece` a field. The sum below
// must stay the same expression as `piece`'s: this unit contracts both alike (a multiply
// and an add may fuse in each); the unit cases MXS-13 and MXS-14 compare them to the bit.
void PiecesOfFields(const decltype(SectionIntegrand::piece) &piece,
                    std::span<const mfem::ParGridFunction *const> fields, int cell,
                    std::span<const mfem::IntegrationPoint> ip,
                    const std::array<double, 3> &p0, const std::array<double, 3> &p1,
                    std::span<double> values)
{
  const std::size_t m = ip.size();
  const mfem::FiniteElementSpace *fes = nullptr;
  bool one = true;
  for (const mfem::ParGridFunction *field : fields)
  {
    fes = (fes == nullptr && field != nullptr) ? field->FESpace() : fes;
    one = one && (field == nullptr || field->FESpace() == fes);
  }
  if (fes == nullptr || !one || cell < 0 || cell >= fes->GetNE() ||
      fes->GetFE(cell)->GetRangeType() == mfem::FiniteElement::SCALAR)
  {
    for (std::size_t f = 0; f < fields.size(); f++)
    {
      piece(fields[f], cell, ip, p0, p1, values.subspan(f * m, m));
    }
    return;
  }
  const mfem::FiniteElement *fe = fes->GetFE(cell);
  mfem::Array<int> vdofs;
  mfem::DofTransformation doftrans;
  fes->GetElementVDofs(cell, vdofs, doftrans);
  std::vector<mfem::Vector> local(fields.size());
  int vdim = 0;
  for (std::size_t f = 0; f < fields.size(); f++)
  {
    if (fields[f])
    {
      fields[f]->GetSubVector(vdofs, local[f]);
      doftrans.InvTransformPrimal(local[f]);
      vdim = fields[f]->VectorDim();
    }
  }
  mfem::DenseMatrix vshape(fe->GetDof(), vdim);
  mfem::ElementTransformation *Tr = fes->GetElementTransformation(cell);
  mfem::Vector E(3);
  for (std::size_t q = 0; q < m; q++)
  {
    Tr->SetIntPoint(&ip[q]);
    fe->CalcVShape(*Tr, vshape);
    for (std::size_t f = 0; f < fields.size(); f++)
    {
      values[f * m + q] = 0.0;
      if (fields[f])
      {
        E.SetSize(vdim);
        vshape.MultTranspose(local[f], E);
        for (int d = 0; d < 3; d++)
        {
          values[f * m + q] += E(d) * (p1[d] - p0[d]);
        }
      }
    }
  }
}

}  // namespace

SectionIntegrand MaxwellSectionIntegrand(MaxwellSectionState &state)
{
  SectionIntegrand out;
  out.piece = [](const mfem::ParGridFunction *field, int cell,
                 std::span<const mfem::IntegrationPoint> ip,
                 const std::array<double, 3> &p0, const std::array<double, 3> &p1,
                 std::span<double> values)
  {
    mfem::Vector E(3);
    for (std::size_t q = 0; q < ip.size(); q++)
    {
      values[q] = 0.0;
      if (field)
      {
        field->GetVectorValue(cell, ip[q], E);
        for (int d = 0; d < 3; d++)
        {
          values[q] += E(d) * (p1[d] - p0[d]);
        }
      }
    }
  };
  out.pieces = [piece = out.piece](std::span<const mfem::ParGridFunction *const> fields,
                                   int cell, std::span<const mfem::IntegrationPoint> ip,
                                   const std::array<double, 3> &p0,
                                   const std::array<double, 3> &p1,
                                   std::span<double> values)
  { PiecesOfFields(piece, fields, cell, ip, p0, p1, values); };
  out.station =
      [&state](std::size_t app, std::size_t j, std::size_t field, const StoredBuild &build,
               std::span<const WallSubSegment> subs, std::span<const double> lengths,
               std::vector<std::vector<PieceValues>> &wall, GroupPotentials &groups)
  {
    auto &reads = state.reads;
    reads.resize(std::max(reads.size(), app + 1));
    reads[app].resize(std::max(reads[app].size(), j + 1));
    reads[app][j].resize(std::max(reads[app][j].size(), field / 2 + 1));
    const std::size_t G = static_cast<std::size_t>(std::max(build.stored.groups, 0));
    groups.potential.assign(G, 0.0);
    groups.spread.assign(G, 0.0);
    try
    {
      const auto told = state.places.find({app, j});  // the feet member's (WR-R54, R75)
      const SectionReadKey key{build.row.name,
                               (told != state.places.end()) ? told->second : 0};
      FormSectionReads(state, build, key.second);
      const auto &runs = state.runs.at(key);
      const auto &feet = state.feet.at(key);
      std::vector<WallPoint> at;
      for (const auto &foot : feet)
      {
        at.insert(at.end(), foot.at.begin(), foot.at.end());
      }
      if (state.pieces.size() != at.size())
      {
        throw std::logic_error("FOOT: the walk told " +
                               std::to_string(state.pieces.size()) +
                               " segments of the section " + build.row.name + "'s " +
                               std::to_string(at.size()) + " foot paths");
      }
      const auto w = MaxwellWallPotentials(subs, lengths, build.stored.group, wall, at);
      std::vector<std::vector<double>> paths(feet.size());
      for (std::size_t f = 0, e = 0; f < feet.size(); f++)  // phi(start) - the integral
      {
        for (std::size_t s = 0; s < feet[f].at.size(); s++, e++)
        {
          paths[f].push_back(w.point[e]);
          for (const auto &piece : state.pieces[e])
          {
            paths[f].back() -= PieceIntegral(piece, piece.t0, piece.t1);
          }
        }
      }
      state.pieces.clear();
      ReadStationPart(w, wall, runs, field % 2, groups, reads[app][j][field / 2], feet,
                      paths);
    }
    catch (const std::exception &e)
    {
      state.defect += std::string(e.what()) + "\n";
      state.pieces.clear();
      groups.conductors = true;
    }
  };
  out.feet = [&state](std::size_t app, std::size_t j, const StoredBuild &build,
                      std::uint8_t places)
  {
    std::vector<std::array<double, 6>> segments;
    state.places[{app, j}] = places;  // the station member's key (WR-R54, R75; WM-R37)
    try
    {
      FormSectionReads(state, build, places);
    }
    catch (const std::exception &)
    {
      return segments;  // the station's read throws the same and tells it
    }
    for (const auto &foot : state.feet.at({build.row.name, places}))
    {
      for (const auto &s : foot.starts)
      {
        segments.push_back({s[0], s[1], foot.point[0], foot.point[1], 0.0, foot.side});
      }
    }
    return segments;
  };
  out.foot = [&state](std::size_t, std::size_t, std::size_t,
                      std::vector<std::vector<PieceValues>> &&pieces)
  { state.pieces = std::move(pieces); };
  return out;
}

std::vector<MaxwellSectionScale> FinishMaxwellSections(
    const MaxwellSectionState &state, std::vector<StretchApplication> &apps,
    const std::vector<SectionStretch> &stretches,
    const std::vector<StretchStations> &stations, const MaxwellServingState *three_d,
    std::size_t fields, MPI_Comm comm, std::vector<MaxwellRunCheck> *rows,
    std::span<const std::vector<char>> in_pass)
{
  std::string defect = state.defect;
  for (const auto &app : apps)
  {
    defect += (app.stretch < stretches.size()) ? "" : "a section run of no stretch\n";
  }
  bool torn = !in_pass.empty() && in_pass.size() != apps.size();
  for (std::size_t ai = 0; !torn && ai < in_pass.size(); ai++)
  {
    torn = in_pass[ai].size() != fields;
  }
  defect += torn ? "the section runs' passes are not one an application and field\n" : "";
  StopOnAnyRank(comm, defect);
  // Whether application ai's run is of field f's own pass (MAJOR-2 of the re-check).
  const auto of_pass = [&](std::size_t ai, std::size_t f)
  { return in_pass.empty() || in_pass[ai][f] != 0; };
  // Per applied run the stations entering its sums: not clipped, and no clipped station in
  // their sub-interval (ruling WR-R9).
  const auto entering = [&](std::size_t ai)
  {
    const auto &app = apps[ai];
    const auto &st = stations.at(app.stretch).stations;
    std::vector<char> left_out, in(st.size(), 0);
    for (std::size_t j = 0; j < st.size() && j < app.stations.size(); j++)
    {
      left_out.resize(std::max(left_out.size(), st[j].interval + 1), 0);
      left_out[st[j].interval] |= app.stations[j].clipped ? 1 : 0;
    }
    for (std::size_t j = 0; j < st.size() && j < app.stations.size(); j++)
    {
      in[j] = (left_out[st[j].interval] == 0 && j < state.reads[ai].size()) ? 1 : 0;
    }
    return in;
  };
  const std::size_t A = std::min(apps.size(), state.reads.size());
  std::vector<double> amax(fields, 0.0);
  for (std::size_t ai = 0; ai < A; ai++)
  {
    const auto in = entering(ai);
    for (std::size_t j = 0; j < in.size(); j++)
    {
      for (std::size_t f = 0; in[j] && f < fields && f < state.reads[ai][j].size(); f++)
      {
        amax[f] =
            of_pass(ai, f) ? std::max(amax[f], state.reads[ai][j][f].amplitude) : amax[f];
      }
    }
  }
  Mpi::GlobalMax(static_cast<int>(fields), amax.data(), comm);
  std::vector<MaxwellSectionScale> out(fields);
  for (std::size_t f = 0; f < fields; f++)
  {
    out[f].sections = amax[f];
    out[f].scale =
        std::max(amax[f], (three_d && f < three_d->amax.size()) ? three_d->amax[f] : 0.0);
  }
  for (std::size_t ai = 0; rows && ai < apps.size(); ai++)  // the runs not read
  {
    const bool word = !apps[ai].fallback.empty();
    for (std::size_t f = 0; (word || ai >= A) && f < fields; f++)
    {
      if (!of_pass(ai, f))
      {
        continue;
      }
      rows->push_back(RunCheckOf(apps[ai], stretches, f));
      rows->back().cause = word ? apps[ai].fallback : "-";
    }
  }
  // WR-R54 (WM-R37), per field over its pass: runs taken out, places, blind groups.
  std::vector<std::array<double, 3>> masked(fields, std::array<double, 3>{});
  for (std::size_t ai = 0; ai < A; ai++)
  {
    auto &app = apps[ai];
    if (!app.fallback.empty() || app.groups.size() < 2 * fields)
    {
      continue;
    }
    const auto in = entering(ai);
    const auto &st = stretches.at(app.stretch);
    const auto pieces =  // a piece a byte (WR-R75: what a split run was); none: one, 0
        st.unread_places.empty() ? std::vector<std::uint8_t>{0} : st.unread_places;
    const auto key_at = [&](std::size_t j)  // the station member's key of station j
    {
      const auto told = state.places.find({ai, j});
      return SectionReadKey{st.build, (told != state.places.end()) ? told->second : 0};
    };
    // Summed over the stretch's pieces, each piece's numbers where a station read its
    // places (its key formed).
    for (const std::uint8_t places : pieces)
    {
      const auto m = state.masked.find(SectionReadKey{st.build, places});
      for (std::size_t f = 0; m != state.masked.end() && f < fields; f++)
      {
        auto &x = masked[f];
        x[0] += of_pass(ai, f) ? m->second[0] : 0.0;
        x[2] += of_pass(ai, f) ? m->second[1] : 0.0;
        x[1] += of_pass(ai, f) ? static_cast<double>(std::popcount(places)) : 0.0;
      }
    }
    for (std::size_t f = 0; f < fields; f++)
    {
      if (!of_pass(ai, f))  // not of this field's own pass: none of its numbers
      {
        continue;
      }
      double reading = 0.0, contact = 0.0, misclosure = 0.0, foot = 0.0;
      double reading_own = MaxwellRunCheck::kNaN, misclosure_own = MaxwellRunCheck::kNaN,
             uncovered = 0.0;                     // M1 MAJOR-2, MINOR-6
      const auto raise = [](double &x, double v)  // NaN until a station has a scale
      { x = std::isnan(x) ? v : std::max(x, v); };
      const MaxwellStationRead *footed = nullptr;  // the station of the largest foot's
      std::size_t footed_j = 0;                    // and its index (its own key)
      double wall_scale = MaxwellRunCheck::kNaN;
      std::array<std::vector<double>, 2> spread;
      for (std::size_t part = 0; part < 2; part++)
      {
        spread[part].assign(app.groups[2 * f + part].potential.size(), 0.0);
      }
      for (std::size_t j = 0; j < in.size(); j++)
      {
        if (!in[j] || f >= state.reads[ai][j].size())
        {
          continue;
        }
        const auto &rd = state.reads[ai][j][f];
        reading = std::max(reading, rd.reading);
        if (rd.contact >= contact)  // the station of the largest (NaN: not read)
        {
          contact = rd.contact, wall_scale = rd.contact_scale;
        }
        if (rd.foot_at >= 0 && rd.foot >= foot)
        {
          foot = rd.foot, footed = &rd, footed_j = j;
        }
        misclosure = std::max(misclosure, std::hypot(rd.misclosure[0], rd.misclosure[1]));
        if (rd.contact_scale > 0.0)  // over the station wall's OWN scale (information)
        {
          raise(reading_own, rd.reading / rd.contact_scale);
          raise(misclosure_own,
                std::hypot(rd.misclosure[0], rd.misclosure[1]) / rd.contact_scale);
        }
        uncovered = std::max(uncovered, rd.uncovered);
        for (std::size_t part = 0; part < 2; part++)
        {
          for (std::size_t k = 0; k < spread[part].size() && k < rd.spread[part].size();
               k++)
          {
            spread[part][k] = std::max(spread[part][k], rd.spread[part][k]);
          }
        }
      }
      const bool by_contact = contact > kContactRunBar;  // WM-R12 (3)
      const bool by_foot = foot > kContactRunBar;        // WM-R33: the same interim bar
      const bool conductors =
          app.groups[2 * f].conductors || app.groups[2 * f + 1].conductors || by_contact ||
          by_foot || (out[f].scale > 0.0 && reading / out[f].scale > kMaxwellReadingBar);
      if (rows)  // THE PER-RUN ROW (WM-R23 (A)): the cause in the order of the bars
      {
        auto x = RunCheckOf(app, stretches, f);
        const bool defect =
            app.groups[2 * f].conductors || app.groups[2 * f + 1].conductors;
        x.cause = defect       ? "DEFECT"
                  : by_contact ? "CONTACT"
                  : by_foot    ? "FOOT"
                               : (conductors ? "READING" : "-");
        for (std::size_t j = 0; defect && x.defect == "-" && j < state.reads[ai].size();
             j++)
        {
          const std::uint8_t d =
              (f < state.reads[ai][j].size()) ? state.reads[ai][j][f].defect : 0;
          x.defect = (d == kReadNotAnchored)     ? "NOT-ANCHORED"
                     : (d == kReadNoReadableRun) ? "NO-READABLE-RUN"
                     : (d == kReadNotFinite)     ? "NOT-FINITE"
                                                 : "-";
        }
        const double scale = (out[f].scale > 0.0) ? out[f].scale : MaxwellRunCheck::kNaN;
        x.reading = reading / scale, x.contact = contact, x.wall_scale = wall_scale;
        x.misclosure = misclosure, x.misclosure_rel = misclosure / scale;
        x.reading_own = reading_own, x.misclosure_own = misclosure_own;
        x.uncovered = uncovered;
        const auto feet = state.feet.find(key_at(footed_j));
        if (footed && feet != state.feet.end())  // WM-R33: the largest difference's foot
        {
          const auto fa = static_cast<std::size_t>(footed->foot_at);
          const auto &re = footed->paths[0][fa], &im = footed->paths[1][fa];
          x.foot = foot, x.foot_group = feet->second[fa].group;
          x.foot_point = feet->second[fa].point;
          x.foot_paths = {re[0], im[0], re[1], im[1]};
        }
        rows->push_back(std::move(x));
      }
      bool sliver = false;  // a sliver stays in every piece's runs (not read either way)
      for (const std::uint8_t places : pieces)
      {
        const auto runs = state.runs.find(SectionReadKey{st.build, places});
        sliver = sliver || (runs != state.runs.end() &&
                            std::any_of(runs->second.begin(), runs->second.end(),
                                        [](const ContactRun &r) { return !r.readable; }));
      }
      auto &o = out[f];
      o.largest_passing =
          by_contact ? o.largest_passing : std::max(o.largest_passing, contact);
      o.smallest_refused =
          by_contact ? std::min(o.smallest_refused, contact) : o.smallest_refused;
      o.contact_runs += by_contact ? 1.0 : 0.0;
      o.sliver_runs += (sliver && !conductors) ? 1.0 : 0.0;
      for (std::size_t part = 0; part < 2; part++)
      {
        auto &g = app.groups[2 * f + part];
        g.spread = spread[part];
        g.conductors = conductors;
        if (conductors)
        {
          app.sums.at(2 * f + part) = {};
        }
      }
    }
  }
  // THE CONTACT RUNS' COUNTS (WM-R12, WM-R13; over ranks, in double): the sections' runs
  // and the 3D reads' owners CONDUCTORS by their contact runs and those served holding a
  // CONTACT-SLIVER; the largest departure that passed, the smallest refused.
  // Per field f at 7 f: its section runs and 3D owners CONDUCTORS and holding a sliver,
  // then its pass's masked runs, places and blind groups (WR-R54); then per field its 3D
  // rows unread and the placements holding one (at the placements booked there).
  std::vector<double> counts(9 * fields, 0.0), range(2 * fields, 0.0);
  for (std::size_t f = 0; three_d && f < fields && f < three_d->unread.size(); f++)
  {
    counts[7 * fields + 2 * f] = three_d->unread[f][0];  // WR-R50 (WM-R35)
    counts[7 * fields + 2 * f + 1] = three_d->unread[f][1];
  }
  for (std::size_t f = 0; f < fields; f++)
  {
    const auto &o = out[f];
    const bool three =
        three_d && f < three_d->contact_count.size() && f < three_d->contact.size();
    counts[7 * f] = o.contact_runs, counts[7 * f + 1] = o.sliver_runs;
    counts[7 * f + 2] = three ? three_d->contact_count[f][0] : 0.0;
    counts[7 * f + 3] = three ? three_d->contact_count[f][1] : 0.0;
    std::copy(masked[f].begin(), masked[f].end(), counts.begin() + 7 * f + 4);
    range[2 * f] = std::max(o.largest_passing, three ? three_d->contact[f][0] : 0.0);
    range[2 * f + 1] =
        -std::min(o.smallest_refused,
                  three ? three_d->contact[f][1] : std::numeric_limits<double>::infinity());
  }
  Mpi::GlobalSum(static_cast<int>(counts.size()), counts.data(), comm);
  Mpi::GlobalMax(static_cast<int>(range.size()), range.data(), comm);
  for (std::size_t f = 0; f < fields; f++)
  {
    auto &o = out[f];
    o.contact_runs = counts[7 * f], o.sliver_runs = counts[7 * f + 1];
    o.contact_3d = counts[7 * f + 2], o.sliver_3d = counts[7 * f + 3];
    o.unread_rows_3d = counts[7 * fields + 2 * f];
    o.unread_placements_3d = counts[7 * fields + 2 * f + 1];
    o.unread_runs_sections = counts[7 * f + 4];
    o.unread_places_sections = counts[7 * f + 5];
    o.blind_groups_sections = counts[7 * f + 6];
    o.largest_passing = range[2 * f], o.smallest_refused = -range[2 * f + 1];
  }
  // THE COUNT OF WM-R6 (information): the 3D reads CONDUCTORS by their own A_max whose
  // reading against the scale is within the bar.
  std::vector<double> stricter(fields, 0.0);
  for (std::size_t r = 0; three_d && r < three_d->reads.size(); r++)
  {
    const auto &read = three_d->reads[r];
    for (std::size_t f = 0; f < fields && f < read.fields.size(); f++)
    {
      const auto &x = read.fields[f].read;
      if (x.has_reading && x.ratio > kMaxwellReadingBar && out[f].scale > 0.0 &&
          x.reading / out[f].scale <= kMaxwellReadingBar)
      {
        stricter[f] += 1.0;
      }
    }
  }
  Mpi::GlobalSum(static_cast<int>(fields), stricter.data(), comm);
  for (std::size_t f = 0; f < fields; f++)
  {
    out[f].stricter = stricter[f];
  }
  return out;
}

}  // namespace palace::identv2
