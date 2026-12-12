// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2maxwellserving.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <exception>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
#include "models/identificationv2application.hpp"
#include "models/identificationv2cellread.hpp"
#include "models/identificationv2contactruns.hpp"
#include "models/identificationv2field.hpp"
#include "models/identificationv2maxwellfeet.hpp"
#include "models/identificationv2stations.hpp"
#include "models/identificationv2walkmeshtables.hpp"
#include "utils/communication.hpp"

namespace palace::identv2
{

namespace
{

// The build's wall, prepared where a placement of it is first read: its contact runs at the
// matching tolerance `t_um` (WM-R13), a CONTACT-SLIVER piece read as free in the load.
const MaxwellHeldWall &HeldWall(const HeldEntries &held, const std::string &name,
                                MaxwellHeldWalls &walls, double t_um)
{
  auto it = walls.find(name);
  if (it == walls.end())
  {
    const StoredBuild &build = held.builds.at(name);
    // The sheet planes of R2.3's feet: z0 and the facing sheet's (EntrySheetPlanes, MX2b).
    const auto planes = EntrySheetPlanes(build.stored, build.sheet,
                                         build.entry.at("frame").at("z0").get<double>());
    MaxwellHeldWall w;
    w.planes = planes.z;
    if (!planes.refusal.empty())
    {
      w.wall.refusal = planes.refusal;
    }
    else
    {
      w.runs = WallContactRuns(build.stored.X, build.stored.cells, build.stored.group,
                               build.sheet, t_um);
      w.wall = PrepareMaxwellWall(build.stored, build.sheet, w.planes, kMaxwellAnchor,
                                  SliverMask(w.runs, build.stored.group.size()));
    }
    if (w.wall.accepted)
    {
      w.readers = EdgeReaders(w.wall, build.sheet);
    }
    it = walls.emplace(name, std::move(w)).first;
  }
  return it->second;
}

// One placement's read on its owner: `pieces` its triangles' (stored triangle = triangle -
// first), ordered by (triangle, segment, t0, t1, holder), piece k's 2 nf values at
// `records[at[k]]` on (the gathered records, read in place), `foot` its feet
// (ReadMaxwellFeet).
MaxwellPlacementRead ReadPlacement(const StoredBuild &build,
                                   const MaxwellHeldWall &held_wall,
                                   const Placement &placement, std::int64_t first,
                                   std::span<const LinePiece> pieces,
                                   std::span<const std::size_t> at, const double *records,
                                   std::size_t nf, const MaxwellFootRead &foot)
{
  MaxwellPlacementRead out;
  // The runs as read (WR-R50): their unread knots out of each run's reading.
  const std::vector<ContactRun> read_runs =
      RunsReadAt(held_wall.runs, placement.unread_contacts);
  out.sliver = std::any_of(read_runs.begin(), read_runs.end(),
                           [](const ContactRun &r) { return !r.readable; });
  const MaxwellWall &held = held_wall.wall;
  if (!held.accepted)
  {
    out.refusal = held.refusal;
    return out;
  }
  const std::size_t ns = held.segment_vertex.size();
  if (foot.off.size() != ns || foot.s[0].size() != nf * ns || foot.s[1].size() != nf * ns)
  {
    throw std::logic_error("a placement's feet are not its wall's");
  }
  out.feet_off_metal = foot.off_metal, out.feet_beyond_thickness = foot.beyond_thickness;
  const std::size_t nt = build.stored.cells.size() / 3;
  // Each triangle's and segment's pieces: [start[6 j + s], start[6 j + s + 1]).
  std::vector<std::size_t> start(kLineSegments * nt + 1, pieces.size());
  for (std::size_t k = pieces.size(); k-- > 0;)
  {
    const std::int64_t j = pieces[k].triangle - first;
    if (pieces[k].segment < 0 || pieces[k].segment >= kLineSegments)
    {
      throw std::logic_error("a line piece's segment is out of range");
    }
    start[kLineSegments * static_cast<std::size_t>(j) + pieces[k].segment] = k;
  }
  for (std::size_t c = start.size() - 1; c-- > 0;)
  {
    start[c] = std::min(start[c], start[c + 1]);
  }
  for (std::size_t c = 0; c + 1 < start.size(); c++)
  {
    out.untiled +=
        TileSegment(pieces.subspan(start[c], start[c + 1] - start[c])).tiled ? 0 : 1;
  }
  out.untiled += foot.untiled;  // R2.3's anchoring feet not tiled or not seeded
  if (out.untiled > 0)
  {
    return out;
  }
  // THE MASKED LOAD (ruling WM-R5 Q2): a foot that is no anchor masked (its contact no
  // anchor, its segment not read), and (WM-R35; WR-R50) every contact row the lookup's map
  // did not read; the anchoring feet's integrals, field after field.
  const std::vector<std::uint8_t> unread =
      ContactReadMask(held_wall.runs, build.stored.group.size(), placement.unread_contacts);
  const bool masking = !placement.unread_contacts.empty();
  MaxwellWall masked;
  std::vector<int> kept;
  std::vector<double> s[2];
  for (std::size_t j = 0; j < ns; j++)
  {
    if (!foot.off[j] && !unread[held.segment_vertex[j]])
    {
      kept.push_back(held.segment_vertex[j]);
    }
  }
  for (std::size_t f = 0; f < nf; f++)
  {
    for (std::size_t j = 0; j < ns; j++)
    {
      for (int p = 0; p < 2 && !foot.off[j] && !unread[held.segment_vertex[j]]; p++)
      {
        s[p].push_back(foot.s[p][f * ns + j]);
      }
    }
  }
  if (kept.size() < ns || masking)
  {
    // The guard's mask on the FAR-FACE vertices beside the slivers and the unread rows.
    std::vector<std::uint8_t> mask = unread;
    for (std::size_t j = 0; j < ns; j++)
    {
      mask[held.segment_vertex[j]] = foot.off[j] || unread[held.segment_vertex[j]];
    }
    masked = PrepareMaxwellWall(build.stored, build.sheet, held_wall.planes, kMaxwellAnchor,
                                mask);
    if (!masked.accepted)
    {
      out.refusal = masked.refusal;
      return out;
    }
    if (masked.segment_vertex != kept)
    {
      throw std::logic_error("a masked wall's R2.3 segments are not the anchoring feet");
    }
  }
  const MaxwellWall &wall = (kept.size() < ns || masking) ? masked : held;
  const std::size_t nk = kept.size();
  const std::size_t ne = wall.edge_owner.size();
  for (std::size_t f = 0; f < nf; f++)
  {
    std::vector<double> edge[2] = {std::vector<double>(3 * nt),
                                   std::vector<double>(3 * nt)};
    std::vector<TriangleMedianLoad> loads(nt);
    for (std::size_t j = 0; j < nt; j++)
    {
      std::vector<SegmentPartial> partials;
      std::vector<MedianPartial> medians;
      for (std::size_t k = start[kLineSegments * j]; k < start[kLineSegments * (j + 1)];
           k++)
      {
        const double re = records[at[k] + 2 * f], im = records[at[k] + 2 * f + 1];
        if (pieces[k].segment < 3)
        {
          partials.push_back({pieces[k].segment, pieces[k].t0, re, im});
        }
        else
        {
          medians.push_back(
              {static_cast<int>(j), pieces[k].segment - 3, pieces[k].stretch, re, im});
        }
      }
      std::vector<double> re, im;
      AssembleSegmentIntegrals(3, partials, re, im);
      for (int k = 0; k < 3; k++)
      {
        edge[0][3 * j + k] = re[k], edge[1][3 * j + k] = im[k];
      }
      const auto load = TriangleMedianLoads(wall, static_cast<int>(j), medians);
      loads[j].triangle = static_cast<int>(j);
      std::copy(load.begin(), load.end(), loads[j].load);
    }
    // e in the stored edge order: per edge its readers' weight x sign x segment integral.
    std::vector<double> e[2] = {std::vector<double>(ne, 0.0), std::vector<double>(ne, 0.0)};
    for (std::size_t i = 0; i < ne; i++)
    {
      for (const auto &r : held_wall.readers[i])
      {
        const std::size_t at = 3 * static_cast<std::size_t>(r.triangle) + r.edge;
        for (int p = 0; p < 2; p++)
        {
          e[p][i] += r.weight * (wall.triangle_signs[at] * edge[p][at]);
        }
      }
    }
    MaxwellPlacementField &mf = out.fields.emplace_back();
    mf.read = ReadMaxwellField(build.stored, wall, e[0], e[1],
                               std::span<const double>(s[0]).subspan(f * nk, nk),
                               std::span<const double>(s[1]).subspan(f * nk, nk), 1.0);
    // THE CONTACT CHECK (WM-R12 (3), WM-R13): the readable pieces' means against V_k over
    // the wall's largest modulus of phi - V_0.
    double scale = 0.0;
    for (std::size_t v = 0; v < mf.read.phi[0].size() && v < mf.read.phi[1].size(); v++)
    {
      scale = std::max(scale, std::hypot(mf.read.phi[0][v] - mf.read.V[0].at(0),
                                         mf.read.phi[1][v] - mf.read.V[1].at(0)));
    }
    mf.contact = ContactRunDeparture(read_runs, mf.read.phi, mf.read.V, scale);
    mf.own_scale = scale;
    // The groups' phase-free spread (M1 MINOR-2): each group's largest |phi_c - V_k| over
    // the sheet contacts the core read (its reading is their largest).
    mf.group_departure.assign(mf.read.V[0].size(), 0.0);
    for (std::size_t g = 0; g < mf.group_departure.size() && g < wall.sheet_contacts.size();
         g++)
    {
      for (const int v : wall.sheet_contacts[g])
      {
        const auto i = static_cast<std::size_t>(v);
        mf.group_departure[g] = std::max(mf.group_departure[g],
                                         std::hypot(mf.read.phi[0][i] - mf.read.V[0][g],
                                                    mf.read.phi[1][i] - mf.read.V[1][g]));
      }
    }
    std::vector<double> b[2];
    MedianLoad(build.stored, wall, mf.read, loads, b);
    // THE READ'S PER-VERTEX POTENTIALS CLEARED (M1 MAJOR-1, ruling WM-R57): read by the
    // contact check, the groups' departures and the load above, by nothing after.
    for (auto &phi : mf.read.phi)
    {
      std::vector<double>().swap(phi);
    }
    for (int p = 0; p < 2; p++)
    {
      PlacementField &pf = mf.part[p];
      pf.groups.potential = mf.read.V[p];
      pf.groups.spread = mf.read.spread;
      pf.amplitudes = ProjectWallLoad(build.stored, build.prepared, b[p], mf.read.V[p]);
      pf.energies = OwnedSlotEnergies(build.stored, pf.amplitudes, placement.owned_slots);
      for (const int slot : placement.owned_slots)  // the per-entry rows' units (W4d)
      {
        pf.slot_energies.push_back(
            OwnedSlotEnergies(build.stored, pf.amplitudes, std::vector<int>{slot}));
      }
      if (build.cell.state == CellState::kRead)  // the consistent total's stored side (W5)
      {
        pf.cell = OwnedCellEnergy(build.cell, pf.amplitudes, placement.owned_slots);
      }
    }
  }
  return out;
}

template <class T>
double BytesOf(const std::vector<T> &v)
{
  return static_cast<double>(v.capacity() * sizeof(T));
}

// The station reads' bytes on this rank (per application, station and field).
double MaxwellStationBytes(const MaxwellSectionState &sections)
{
  double b = 0.0;
  for (const auto &app : sections.reads)
  {
    for (const auto &station : app)
    {
      for (const auto &rd : station)
      {
        for (std::size_t p = 0; p < 2; p++)
        {
          b += BytesOf(rd.potential[p]) + BytesOf(rd.on_plane[p]) + BytesOf(rd.spread[p]);
          for (const auto &v : rd.paths[p])
          {
            b += BytesOf(v);
          }
        }
        b += BytesOf(rd.knot) + BytesOf(rd.wall);
      }
    }
  }
  return b;
}

// The reads' bytes on this rank (MaxwellServedEnergies::read_bytes).
double MaxwellReadBytes(const std::vector<MaxwellPlacementRead> &reads,
                        const MaxwellSectionState &sections)
{
  double b = 0.0;
  for (const auto &r : reads)
  {
    for (const auto &f : r.fields)
    {
      b += BytesOf(f.read.phi[0]) + BytesOf(f.read.phi[1]) + BytesOf(f.read.V[0]) +
           BytesOf(f.read.V[1]) + BytesOf(f.read.spread) + BytesOf(f.group_departure);
      for (const auto &p : f.part)
      {
        b += BytesOf(p.groups.potential) + BytesOf(p.groups.spread) +
             BytesOf(p.amplitudes) + BytesOf(p.energies) + BytesOf(p.slot_energies);
      }
    }
  }
  return b + MaxwellStationBytes(sections);
}

// ONE PIECE'S LINE INTEGRALS ON A FIRST-ORDER NEDELEC SIMPLEX, every field part: out[c] +=
// weight (shape(point) inverse)^T local[:, c] . d over the piece's points (each x y z
// weight), as mfem forms a Nedelec simplex's CalcVShape(T, shape): CalcVShape(ip,
// reference), then Mult(reference, inverse, shape). THE ONE BODY OF THIS ARITHMETIC (never
// inlined): the cell's rank and a rank that helps it call the same code on the same
// numbers.
[[gnu::noinline]] void
AffinePieceIntegrals(const mfem::FiniteElement &fe, const mfem::DenseMatrix &inverse,
                     const mfem::DenseMatrix &local, const double *d, const double *points,
                     int count, mfem::DenseMatrix &reference, mfem::DenseMatrix &vshape,
                     mfem::Vector &value, double *out)
{
  const int dof = local.Height(), parts = local.Width();
  for (int g = 0; g < count; g++)
  {
    mfem::IntegrationPoint ip;
    ip.Set3(points[4 * g], points[4 * g + 1], points[4 * g + 2]);
    fe.CalcVShape(ip, reference);
    mfem::Mult(reference, inverse, vshape);
    for (int c = 0; c < parts; c++)
    {
      const mfem::Vector column(const_cast<double *>(local.GetColumn(c)), dof);
      vshape.MultTranspose(column, value);
      double dot = 0.0;
      for (int k = 0; k < 3; k++)
      {
        dot += value(k) * d[k];
      }
      out[c] += points[4 * g + 3] * dot;
    }
  }
}

// THE CELL'S OWN DATA ONCE A RUN OF PIECES IN ONE CELL (the pieces come triangle after
// triangle, a triangle's pieces mostly in one cell): its element, its local dofs of every
// field part (a real field's Im: 0), its transformation. On a first-order simplex (one
// Jacobian at every point: its nodal shapes' reference gradients are constants formed from
// exact terms) with a Nedelec simplex element the cell is `affine`: its inverse Jacobian
// is taken once, at the first point asked.
struct HeldCell
{
  mfem::ParMesh &mesh;
  const mfem::ParFiniteElementSpace *fes;
  std::span<const MaxwellFieldParts> fields;
  int element = -1, dof = 0;
  const mfem::FiniteElement *fe = nullptr;
  mfem::IsoparametricTransformation T;
  mfem::DenseMatrix local, inverse;
  bool affine = false, inverse_set = false;
  mfem::Array<int> vdofs;
  mfem::DofTransformation doftrans;
  mfem::Vector part;
  void Hold(int e)
  {
    if (e == element)
    {
      return;
    }
    element = e;
    const std::size_t nf = fields.size();
    fe = fes->GetFE(e);
    dof = fe->GetDof();
    fes->GetElementVDofs(e, vdofs, doftrans);
    local.SetSize(dof, static_cast<int>(2 * nf));
    local = 0.0;
    for (std::size_t f = 0; f < nf; f++)
    {
      for (int p = 0; p < 2; p++)
      {
        const mfem::ParGridFunction *gf = (p == 0) ? fields[f].re : fields[f].im;
        if (gf)
        {
          gf->GetSubVector(vdofs, part);
          doftrans.InvTransformPrimal(part);
          std::copy(part.begin(), part.end(), local.GetColumn(static_cast<int>(2 * f) + p));
        }
      }
    }
    mesh.GetElementTransformation(e, &T);
    affine = T.Order() <= 1 &&
             (dynamic_cast<const mfem::ND_TetrahedronElement *>(fe) != nullptr ||
              dynamic_cast<const mfem::ND_TriangleElement *>(fe) != nullptr);
    inverse_set = false;
  }
  const mfem::DenseMatrix &Inverse(const mfem::IntegrationPoint &ip)
  {
    if (!inverse_set)
    {
      T.SetIntPoint(&ip);
      inverse = T.InverseJacobian();
      inverse_set = true;
    }
    return inverse;
  }
};

// A piece's points as AffinePieceIntegrals reads them (x y z weight each).
void PackPoints(const std::vector<LinePoint> &points, std::vector<double> &packed)
{
  packed.resize(4 * points.size());
  for (std::size_t g = 0; g < points.size(); g++)
  {
    packed[4 * g] = points[g].ip.x, packed[4 * g + 1] = points[g].ip.y;
    packed[4 * g + 2] = points[g].ip.z, packed[4 * g + 3] = points[g].weight;
  }
}

// The fields' one Nedelec space (else std::invalid_argument, as IntegrateSegmentPieces).
const mfem::ParFiniteElementSpace *
SharedNedelecSpace(std::span<const MaxwellFieldParts> fields)
{
  const mfem::ParFiniteElementSpace *fes =
      (!fields.empty() && fields[0].re) ? fields[0].re->ParFESpace() : nullptr;
  bool shared = fes != nullptr && fes->GetVDim() == 1 &&
                fes->FEColl()->GetRangeType(3) == mfem::FiniteElement::VECTOR;
  for (const auto &f : fields)
  {
    shared =
        shared && f.re && f.re->ParFESpace() == fes && (!f.im || f.im->ParFESpace() == fes);
  }
  if (!shared)
  {
    throw std::invalid_argument("IntegrateLinePieces: the fields' parts do not share one "
                                "Nedelec space");
  }
  return fes;
}

// The integrals of pieces [first, last) into `values` (2 x fields a piece, zero before):
// IntegrateSegmentPieces's loop.
void IntegratePieceRange(mfem::ParMesh &mesh, std::span<const LinePiece> pieces,
                         std::size_t first, std::size_t last,
                         std::span<const MaxwellFieldParts> fields,
                         const std::function<LineSegment(std::size_t)> &segment_of,
                         std::vector<double> &values)
{
  const std::size_t nf = fields.size();
  const mfem::ParFiniteElementSpace *fes = SharedNedelecSpace(fields);
  const auto rule = GaussLegendre(LineGaussCount(fes->GetMaxElementOrder()));
  HeldCell cell{mesh, fes, fields};
  mfem::Vector value(3);
  mfem::DenseMatrix vshape, reference;
  std::vector<double> packed;
  for (std::size_t i = first; i < last; i++)
  {
    const auto &piece = pieces[i];
    const LineSegment segment = segment_of(i);
    const double d[3] = {segment.p1[0] - segment.p0[0], segment.p1[1] - segment.p0[1],
                         segment.p1[2] - segment.p0[2]};
    cell.Hold(piece.element);
    vshape.SetSize(cell.dof, 3);
    reference.SetSize(cell.dof, cell.fe->GetDim());
    const auto points = PieceGaussPoints(mesh, piece, segment, rule);
    if (cell.affine && !points.empty())
    {
      PackPoints(points, packed);
      AffinePieceIntegrals(*cell.fe, cell.Inverse(points[0].ip), cell.local, d,
                           packed.data(), static_cast<int>(points.size()), reference,
                           vshape, value, &values[2 * nf * i]);
      continue;
    }
    for (const auto &point : points)
    {
      cell.T.SetIntPoint(&point.ip);
      cell.fe->CalcVShape(cell.T, vshape);
      for (int c = 0; c < 2 * static_cast<int>(nf); c++)
      {
        const mfem::Vector column(cell.local.GetColumn(c), cell.dof);
        vshape.MultTranspose(column, value);
        double dot = 0.0;
        for (int k = 0; k < 3; k++)
        {
          dot += value(k) * d[k];
        }
        values[2 * nf * i + c] += point.weight * dot;
      }
    }
  }
}

}  // namespace

std::vector<double>
IntegrateSegmentPieces(mfem::ParMesh &mesh, std::span<const LinePiece> pieces,
                       std::span<const MaxwellFieldParts> fields,
                       const std::function<LineSegment(std::size_t)> &segment_of)
{
  const std::size_t nf = fields.size();
  std::vector<double> values(2 * nf * pieces.size(), 0.0);
  if (nf == 0)
  {
    return values;
  }
  IntegratePieceRange(mesh, pieces, 0, pieces.size(), fields, segment_of, values);
  return values;
}

namespace
{

// A piece's segment from its visit's placed vertices (`visits`, ordered by (owner,
// triangle): LineSegmentsOf): a triangle's six segments once a run of its pieces (the
// pieces come triangle after triangle): the same segments as formed a piece at a time.
struct VisitSegments
{
  WalkMesh &walk;
  std::span<const LinePiece> pieces;
  std::span<const WalkVisit> visits;
  double tau;
  bool kept = false;
  int kept_owner = 0;
  std::int64_t kept_triangle = 0;
  std::array<LineSegment, kLineSegments> segments{};
  LineSegment operator()(std::size_t i)
  {
    const auto &piece = pieces[i];
    if (kept && piece.owner == kept_owner && piece.triangle == kept_triangle)
    {
      return segments[static_cast<std::size_t>(piece.segment)];
    }
    const auto at = std::lower_bound(
        visits.begin(), visits.end(), piece, [](const WalkVisit &v, const LinePiece &p)
        { return std::tie(v.owner, v.triangle) < std::tie(p.owner, p.triangle); });
    if (at == visits.end() || at->owner != piece.owner || at->triangle != piece.triangle)
    {
      throw std::logic_error("IDENTIFICATION v2 STOP in the Maxwell line integrals: a "
                             "piece has no visit of its triangle");
    }
    PlacedTriangle t;
    t.vertex = at->vertex;
    t.orientation = at->orientation;
    segments = LineSegmentsOf(t, walk.lattice, tau);
    kept = true, kept_owner = piece.owner, kept_triangle = piece.triangle;
    return segments[static_cast<std::size_t>(piece.segment)];
  }
};

// THE PLAN OF THE LEVELLING, the same on every rank from the ranks' piece counts: the
// target a rank (the mean, rounded up); a rank that may give and holds more than `above`
// targets GIVES what it holds beyond the target; a rank below the target HELPS; each
// giving rank's window of the helping ranks is in proportion to what it gives (one rank
// at least; windows may share a rank); the rounds: a giving rank sends at most
// kLevelSlice pieces a round, dealt evenly over its window.
struct LevelPlan
{
  std::int64_t target = 0;
  std::vector<int> giving, helping;  // ranks, increasing
  std::vector<int> first, count;     // per giving rank: its window of `helping`
  int rounds = 0;
};
constexpr std::int64_t kLevelSlice = std::int64_t(1) << 19;

LevelPlan PlanLevelling(std::span<const std::int64_t> load,
                        std::span<const std::int64_t> may_give, double above)
{
  LevelPlan plan;
  const auto ranks = static_cast<std::int64_t>(load.size());
  std::int64_t total = 0;
  for (const auto l : load)
  {
    total += l;
  }
  plan.target = (total + ranks - 1) / ranks;
  std::vector<std::int64_t> beyond;
  std::int64_t all = 0;
  for (std::int64_t r = 0; r < ranks; r++)
  {
    if (may_give[r] != 0 && load[r] > plan.target &&
        static_cast<double>(load[r]) > above * static_cast<double>(plan.target))
    {
      plan.giving.push_back(static_cast<int>(r));
      beyond.push_back(load[r] - plan.target), all += beyond.back();
    }
    else if (load[r] < plan.target)
    {
      plan.helping.push_back(static_cast<int>(r));
    }
  }
  if (plan.giving.empty() || plan.helping.empty())
  {
    return LevelPlan{plan.target, {}, {}, {}, {}, 0};
  }
  const auto H = static_cast<std::int64_t>(plan.helping.size());
  std::int64_t before = 0;
  for (const auto b : beyond)
  {
    std::int64_t low = std::min(H - 1, (H * before) / all);
    before += b;
    const std::int64_t high = std::max(low + 1, std::min(H, (H * before) / all));
    plan.first.push_back(static_cast<int>(low));
    plan.count.push_back(static_cast<int>(high - low));
    plan.rounds =
        std::max(plan.rounds, static_cast<int>((b + kLevelSlice - 1) / kLevelSlice));
  }
  return plan;
}

// A PACKET OF PIECES FOR A HELPING RANK: {dof, parts, points a piece, cells, pieces}, then
// a cell: its inverse Jacobian (9) and local dofs (dof x parts); then a piece: its cell's
// place in the packet, d (3), its points (x y z weight each).
constexpr std::size_t kPacketHead = 5;

// The values of a packet's pieces (parts a piece) by AffinePieceIntegrals on the space's
// tetrahedron `tet`: what the cell's rank computes for them.
std::vector<double> HelpPieces(const mfem::FiniteElement &tet, std::span<const double> in)
{
  if (in.size() < kPacketHead)
  {
    throw std::logic_error("a packet of line pieces is cut short");
  }
  const auto dof = static_cast<std::size_t>(in[0]), parts = static_cast<std::size_t>(in[1]);
  const auto G = static_cast<std::size_t>(in[2]), cells = static_cast<std::size_t>(in[3]);
  const auto pieces = static_cast<std::size_t>(in[4]);
  const std::size_t a_cell = 9 + dof * parts, a_piece = 4 + 4 * G;
  if (static_cast<int>(dof) != tet.GetDof() || tet.GetDim() != 3 ||
      in.size() != kPacketHead + cells * a_cell + pieces * a_piece)
  {
    throw std::logic_error("a packet of line pieces is not of this space's tetrahedron");
  }
  std::vector<double> out(parts * pieces, 0.0);
  mfem::Vector value(3);
  mfem::DenseMatrix vshape(static_cast<int>(dof), 3), reference(static_cast<int>(dof), 3);
  const double *cell0 = in.data() + kPacketHead, *piece0 = cell0 + cells * a_cell;
  for (std::size_t q = 0; q < pieces; q++)
  {
    const double *p = piece0 + q * a_piece;
    const auto k = static_cast<std::size_t>(p[0]);
    if (k >= cells)
    {
      throw std::logic_error("a packet's line piece names no cell of the packet");
    }
    double *c = const_cast<double *>(cell0 + k * a_cell);  // read only below
    const mfem::DenseMatrix inverse(c, 3, 3);
    const mfem::DenseMatrix local(c + 9, static_cast<int>(dof), static_cast<int>(parts));
    AffinePieceIntegrals(tet, inverse, local, p + 1, p + 4, static_cast<int>(G), reference,
                         vshape, value, &out[parts * q]);
  }
  return out;
}

// A packet a giving rank sent: its helping rank and its pieces: [first, last) but `here`
// (increasing: the pieces integrated on the giving rank instead).
struct SentPacket
{
  int helper = 0;
  std::size_t first = 0, last = 0;
  std::vector<std::size_t> here;
};

// One giving rank's round: pieces [first, last) dealt evenly, in order, into a packet a
// helping rank of its window (`sent`: the packets). A piece whose cell is not a
// first-order tetrahedron of `tet` is integrated here instead.
void PackPieces(mfem::ParMesh &mesh, std::span<const LinePiece> pieces, std::size_t first,
                std::size_t last, std::span<const MaxwellFieldParts> fields,
                const std::function<LineSegment(std::size_t)> &segment_of,
                const mfem::FiniteElement *tet, std::span<const int> window,
                std::vector<std::vector<double>> &to, std::vector<SentPacket> &sent,
                std::vector<double> &values)
{
  const std::size_t nf = fields.size(), parts = 2 * nf, n = last - first;
  const mfem::ParFiniteElementSpace *fes = SharedNedelecSpace(fields);
  const auto rule = GaussLegendre(LineGaussCount(fes->GetMaxElementOrder()));
  const std::size_t G = rule.x.size();
  HeldCell cell{mesh, fes, fields};
  std::vector<double> packed;
  for (std::size_t w = 0; w < window.size(); w++)
  {
    const std::size_t a = first + n * w / window.size(),
                      b = first + n * (w + 1) / window.size();
    std::vector<double> cells, body;
    std::vector<std::size_t> here;
    std::vector<std::pair<int, std::size_t>> slots;  // (element, its place), by element
    for (std::size_t i = a; i < b; i++)
    {
      const auto &piece = pieces[i];
      const LineSegment segment = segment_of(i);
      cell.Hold(piece.element);
      const auto points = PieceGaussPoints(mesh, piece, segment, rule);
      if (!cell.affine || cell.fe != tet || points.size() != G || G == 0)
      {
        IntegratePieceRange(mesh, pieces, i, i + 1, fields, segment_of, values);
        here.push_back(i);
        continue;
      }
      auto at = std::lower_bound(slots.begin(), slots.end(),
                                 std::pair<int, std::size_t>{piece.element, 0});
      if (at == slots.end() || at->first != piece.element)
      {
        at = slots.insert(at, {piece.element, cells.size() / (9 + cell.dof * parts)});
        const mfem::DenseMatrix &inverse = cell.Inverse(points[0].ip);
        cells.insert(cells.end(), inverse.Data(), inverse.Data() + 9);
        cells.insert(cells.end(), cell.local.Data(), cell.local.Data() + cell.dof * parts);
      }
      PackPoints(points, packed);
      body.push_back(static_cast<double>(at->second));
      for (int k = 0; k < 3; k++)
      {
        body.push_back(segment.p1[k] - segment.p0[k]);
      }
      body.insert(body.end(), packed.begin(), packed.end());
    }
    if (here.size() == b - a)
    {
      continue;
    }
    auto &packet = to[static_cast<std::size_t>(window[w])];
    packet = {static_cast<double>(tet->GetDof()), static_cast<double>(parts),
              static_cast<double>(G), static_cast<double>(slots.size()),
              static_cast<double>(b - a - here.size())};
    packet.insert(packet.end(), cells.begin(), cells.end());
    packet.insert(packet.end(), body.begin(), body.end());
    sent.push_back({window[w], a, b, std::move(here)});
  }
}

}  // namespace

std::vector<double> IntegrateLinePieces(WalkMesh &walk, std::span<const LinePiece> pieces,
                                        std::span<const WalkVisit> visits,
                                        std::span<const MaxwellFieldParts> fields,
                                        double tau)
{
  VisitSegments segment_of{walk, pieces, visits, tau};
  return IntegrateSegmentPieces(walk.mesh, pieces, fields, std::ref(segment_of));
}

std::vector<double> IntegrateLinePiecesLevelled(WalkMesh &walk,
                                                std::span<const LinePiece> pieces,
                                                std::span<const WalkVisit> visits,
                                                std::span<const MaxwellFieldParts> fields,
                                                double tau, double above)
{
  MPI_Comm comm = walk.mesh.GetComm();
  const int P = Mpi::Size(comm), rank = Mpi::Rank(comm);
  const std::size_t nf = fields.size(), parts = 2 * nf;
  std::vector<double> values(parts * pieces.size(), 0.0);
  if (nf == 0)
  {
    return values;
  }
  // A throw of this rank's own work is kept until the rounds are over (the others wait in
  // them), then raised: the caller tells it on every rank.
  std::exception_ptr failed;
  const auto fallible = [&failed](const auto &work)
  {
    try
    {
      if (!failed)
      {
        work();
      }
    }
    catch (...)
    {
      failed = std::current_exception();
    }
  };
  VisitSegments segments{walk, pieces, visits, tau};
  const std::function<LineSegment(std::size_t)> segment_of = std::ref(segments);
  const mfem::FiniteElement *tet = nullptr;
  std::vector<std::int64_t> counts(2 * static_cast<std::size_t>(P), 0);
  fallible(
      [&]
      {
        const auto *fes = SharedNedelecSpace(fields);
        tet = dynamic_cast<const mfem::ND_TetrahedronElement *>(
            fes->FEColl()->FiniteElementForGeometry(mfem::Geometry::TETRAHEDRON));
        counts[static_cast<std::size_t>(rank)] = static_cast<std::int64_t>(pieces.size());
        if (tet != nullptr && !pieces.empty())  // may it give: its first cell tells
        {
          HeldCell cell{walk.mesh, fes, fields};
          cell.Hold(pieces[0].element);
          counts[static_cast<std::size_t>(P + rank)] =
              (cell.affine && cell.fe == tet) ? 1 : 0;
        }
      });
  Mpi::GlobalSum(2 * P, counts.data(), comm);
  const std::span<const std::int64_t> all(counts);
  const LevelPlan plan = PlanLevelling(all.first(static_cast<std::size_t>(P)),
                                       all.last(static_cast<std::size_t>(P)), above);
  const auto me = std::find(plan.giving.begin(), plan.giving.end(), rank);
  const bool giving = me != plan.giving.end();
  const std::size_t keep =
      giving ? std::min(pieces.size(), static_cast<std::size_t>(plan.target))
             : pieces.size();
  // THE GIVING RANKS' ROUNDS FIRST: every packet is out before any rank integrates, so a
  // helping rank's work runs beside the giving rank's own (a helping rank keeps what it
  // got: at most about a target's pieces).
  const auto all_ranks = static_cast<std::size_t>(P);
  const auto rounds = static_cast<std::size_t>(plan.rounds);
  std::vector<std::vector<SentPacket>> sent(rounds);
  std::vector<std::vector<std::pair<int, std::vector<double>>>> got(rounds), made(rounds);
  std::size_t next = keep;
  double given = 0.0, helped = 0.0;  // pieces, for the stage line
  for (std::size_t round = 0; round < rounds; round++)
  {
    std::vector<std::vector<double>> to(all_ranks);
    if (giving && next < pieces.size())
    {
      const std::size_t last =
          std::min(pieces.size(), next + static_cast<std::size_t>(kLevelSlice));
      const auto j = static_cast<std::size_t>(me - plan.giving.begin());
      const std::span<const int> window(plan.helping.data() + plan.first[j],
                                        static_cast<std::size_t>(plan.count[j]));
      auto &packets = sent[round];
      fallible(
          [&]
          {
            PackPieces(walk.mesh, pieces, next, last, fields, segment_of, tet, window, to,
                       packets, values);
          });
      if (failed)
      {
        to.assign(all_ranks, {}), packets.clear();
      }
      next = last;
    }
    auto from = Exchange(std::move(to), comm);
    for (std::size_t r = 0; r < from.size(); r++)
    {
      if (!from[r].empty())
      {
        got[round].emplace_back(static_cast<int>(r), std::move(from[r]));
      }
    }
  }
  // EVERY RANK'S OWN PIECES, then the packets it got.
  fallible(
      [&] { IntegratePieceRange(walk.mesh, pieces, 0, keep, fields, segment_of, values); });
  for (std::size_t round = 0; round < rounds; round++)
  {
    for (auto &packet : got[round])
    {
      std::vector<double> out;
      fallible(
          [&]
          {
            if (tet == nullptr)
            {
              throw std::logic_error("a rank asked to help holds no tetrahedron");
            }
            out = HelpPieces(*tet, packet.second);
            helped += static_cast<double>(out.size() / parts);
          });
      made[round].emplace_back(packet.first, std::move(out));
      std::vector<double>().swap(packet.second);
    }
  }
  // THE VALUES BACK, a round's at a time, each to its piece.
  for (std::size_t round = 0; round < rounds; round++)
  {
    std::vector<std::vector<double>> back(all_ranks);
    for (auto &out : made[round])
    {
      back[static_cast<std::size_t>(out.first)] = std::move(out.second);
    }
    const auto values_of = Exchange(std::move(back), comm);
    for (const SentPacket &packet : sent[round])
    {
      const auto &r = values_of[static_cast<std::size_t>(packet.helper)];
      const std::size_t count = packet.last - packet.first - packet.here.size();
      if (r.size() != parts * count)
      {
        fallible(
            []
            {
              throw std::logic_error("IDENTIFICATION v2 STOP in the Maxwell line "
                                     "integrals: a helping rank gave no values");
            });
        continue;
      }
      std::size_t q = 0, h = 0;
      for (std::size_t i = packet.first; i < packet.last; i++)
      {
        if (h < packet.here.size() && packet.here[h] == i)
        {
          h++;
          continue;
        }
        std::copy_n(r.begin() + parts * q, parts, values.begin() + parts * i);
        q++;
      }
      given += static_cast<double>(count);
    }
  }
  ServingPartAdd("the line pieces given to helping ranks (count)", given);
  ServingPartAdd("the line pieces helped (count)", helped);
  if (failed)
  {
    std::rethrow_exception(failed);
  }
  return values;
}

std::vector<MaxwellPlacementRead>
ReadMaxwellChunk(WalkMesh &walk, const std::vector<Placement> &placements,
                 const LocatedWalls &located, const WalkedWalls &walked,
                 const HeldEntries &held, MaxwellHeldWalls &walls,
                 std::span<const MaxwellFieldParts> fields, double tau,
                 const MaxwellFeet &feet, double t_um)
{
  MPI_Comm comm = walk.mesh.GetComm();
  const std::size_t nf = fields.size();
  std::string error;
  std::vector<LinePiece> local;
  std::vector<double> values;
  try
  {
    {
      const ServingPartTimer timer("the lines clipped");
      local = ClipVisitedLines(walk, walked.visits, tau);
    }
    // What a rank's cells work on: the triangles' visits and their lines' pieces (a
    // piece holds 2 x fields values here and again on its owner).
    ServingPartAdd("the triangles' visits (count)",
                   static_cast<double>(walked.visits.size()));
    ServingPartAdd("the line pieces (count)", static_cast<double>(local.size()));
  }
  catch (const std::exception &e)
  {
    error = e.what(), local.clear();
  }
  StopOnAnyRank(comm, error);  // before the integrals' collective rounds
  try
  {
    const ServingPartTimer timer("the line integrals");
    values = IntegrateLinePiecesLevelled(walk, local, walked.visits, fields, tau);
  }
  catch (const std::exception &e)
  {
    error = e.what(), local.clear(), values.clear();
  }
  StopOnAnyRank(comm, error);
  const auto gather_started = std::chrono::steady_clock::now();
  // The pieces on their owners, their values read in place (a value once on its cell's
  // rank and once on its owner while the exchange runs; the cell side's lists released).
  const GatheredLinePieces gathered =
      GatherLinePiecesInPlace(local, std::move(values), static_cast<int>(2 * nf), comm);
  std::vector<LinePiece>().swap(local);
  const std::vector<LinePiece> &owned = gathered.pieces;
  const auto since = [](std::chrono::steady_clock::time_point t)
  { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count(); };
  ServingPartAdd("the pieces gathered", since(gather_started));
  const auto feet_started = std::chrono::steady_clock::now();
  // R2.3'S FEET (MX2b): each walked placement's wall held on its owner, then the feet.
  std::vector<const MaxwellWall *> wall_of(placements.size(), nullptr);
  try
  {
    for (std::size_t p = 0; p < placements.size(); p++)
    {
      if (walked.offsets.at(p) != walked.offsets.at(p + 1))
      {
        wall_of[p] = &HeldWall(held, placements[p].build, walls, t_um).wall;
      }
    }
  }
  catch (const std::exception &e)
  {
    error = std::string("IDENTIFICATION v2 STOP in the Maxwell read: ") + e.what();
  }
  StopOnAnyRank(comm, error);
  const auto foot = ReadMaxwellFeet(walk, placements, located, held, wall_of, fields, feet);
  ServingPartAdd("the walls prepared and the feet", since(feet_started));
  const ServingPartTimer solves("the wall solves");
  std::vector<MaxwellPlacementRead> out(placements.size());
  try
  {
    const auto Below = [](const LinePiece &piece, std::int64_t t)
    { return piece.triangle < t; };
    std::size_t used = 0;
    for (std::size_t p = 0; p < placements.size(); p++)
    {
      const auto first = static_cast<std::int64_t>(walked.offsets.at(p)),
                 last = static_cast<std::int64_t>(walked.offsets.at(p + 1));
      if (first == last)
      {
        continue;
      }
      const StoredBuild &build = held.builds.at(placements[p].build);
      if (static_cast<std::size_t>(last - first) != build.stored.cells.size() / 3)
      {
        throw std::logic_error("a walked placement's triangles are not its build's");
      }
      const auto a = static_cast<std::size_t>(
          std::lower_bound(owned.begin(), owned.end(), first, Below) - owned.begin());
      const auto b = static_cast<std::size_t>(
          std::lower_bound(owned.begin(), owned.end(), last, Below) - owned.begin());
      used += b - a;
      out[p] = ReadPlacement(build, HeldWall(held, placements[p].build, walls, t_um),
                             placements[p], first,
                             std::span<const LinePiece>(owned).subspan(a, b - a),
                             std::span<const std::size_t>(gathered.at).subspan(a, b - a),
                             gathered.records.data(), nf, foot[p]);
    }
    if (used != owned.size())
    {
      throw std::logic_error("a line piece belongs to no placement of the chunk");
    }
  }
  catch (const std::exception &e)
  {
    error = std::string("IDENTIFICATION v2 STOP in the Maxwell read: ") + e.what();
  }
  StopOnAnyRank(comm, error);
  return out;
}

std::vector<double> FinishMaxwellReads(std::vector<MaxwellPlacementRead> &reads,
                                       std::size_t fields, MPI_Comm comm,
                                       std::span<const std::uint8_t> booked)
{
  std::vector<double> amax(fields, 0.0);
  bool defect = !booked.empty() && booked.size() != reads.size() * 2 * fields;
  for (std::size_t i = 0; i < reads.size() && !defect; i++)
  {
    const auto &r = reads[i];
    defect = defect || (!r.fields.empty() && r.fields.size() != fields);
    for (std::size_t f = 0; f < r.fields.size() && !defect; f++)
    {
      if (booked.empty() || booked[i * 2 * fields + 2 * f] != 0)
      {
        amax[f] = std::max(amax[f], r.fields[f].read.entry_amplitude);
      }
    }
  }
  Mpi::GlobalOr(1, &defect, comm);
  if (defect)
  {
    throw std::logic_error(
        "IDENTIFICATION v2 STOP in the Maxwell read: a placement's reads "
        "are not one a field");
  }
  Mpi::GlobalMax(static_cast<int>(fields), amax.data(), comm);
  for (auto &r : reads)
  {
    for (std::size_t f = 0; f < r.fields.size(); f++)
    {
      MaxwellFieldRead &read = r.fields[f].read;
      read.has_reading = amax[f] > 0.0;
      read.ratio = read.has_reading ? read.reading / amax[f] : 0.0;
      for (auto &g : read.spread)
      {
        g = read.has_reading ? g / amax[f] : 0.0;
      }
      // The record's groups' spread: the phase-free form over A_max (M1 MINOR-2); the
      // core's per-part range stays in `read`.
      std::vector<double> spread = r.fields[f].group_departure;
      for (auto &g : spread)
      {
        g = read.has_reading ? g / amax[f] : 0.0;
      }
      r.fields[f].part[0].groups.spread = spread;
      r.fields[f].part[1].groups.spread = spread;
    }
  }
  return amax;
}

std::vector<double> MaxwellOwnReadingsOnRoot(std::span<const MaxwellPlacementRead> reads,
                                             MPI_Comm comm,
                                             std::span<const std::uint8_t> booked)
{
  std::vector<double> local;
  for (std::size_t i = 0; i < reads.size(); i++)
  {
    const auto &r = reads[i];
    for (std::size_t f = 0; r.owner >= 0 && f < r.fields.size(); f++)
    {
      if (!booked.empty() && booked[i * 2 * r.fields.size() + 2 * f] == 0)
      {
        continue;  // PROTOTYPE ONLY (V3): not booked at this field
      }
      const auto &x = r.fields[f];
      const double own = (x.own_scale > 0.0) ? x.read.reading / x.own_scale : 0.0;
      local.insert(local.end(), {static_cast<double>(r.owner), static_cast<double>(f),
                                 x.read.r, own, x.read.imaginary_share});
    }
  }
  return Mpi::GatherLarge(local, 0, comm);
}

ChunkConsumer MaxwellChunkConsumer(MaxwellServingState &state)
{
  return [&state](const WalkedChunk &chunk)
  {
    auto &serving = chunk.serving;
    state.reads.resize(serving.size());
    if (chunk.last)
    {
      // PROTOTYPE ONLY (form V3): this rank's booked flags (empty: all booked).
      const std::span<const std::uint8_t> booked =
          state.placing ? std::span<const std::uint8_t>(state.placing->block)
                        : std::span<const std::uint8_t>();
      state.amax = FinishMaxwellReads(state.reads, state.fields.size(),
                                      state.walk.mesh.GetComm(), booked);
      const std::size_t F = state.fields.size();
      state.contact_count.assign(F, {0.0, 0.0});
      state.contact.assign(F, {0.0, std::numeric_limits<double>::infinity()});
      state.unread_rows = 0.0, state.unread_placements = 0.0;
      for (std::size_t i = 0; i < serving.size(); i++)
      {
        auto &s = serving[i];
        const auto &r = state.reads[i];
        state.unread_rows += static_cast<double>(s.unread_contacts);  // WR-R50's count
        state.unread_placements += (s.unread_contacts > 0) ? 1.0 : 0.0;
        if (s.by != ServedBy::kStoredModel || r.fields.empty())
        {
          continue;
        }
        s.fields.clear();
        for (std::size_t f = 0; f < r.fields.size() && f < F; f++)
        {
          const auto &field = r.fields[f];
          const bool by_contact = field.contact > kContactRunBar;  // WM-R12 (3), WM-R13
          const bool conductors = by_contact || field.read.ratio > kMaxwellReadingBar;
          if (booked.empty() || booked[i * 2 * F + 2 * f] != 0)  // V3: the booked alone
          {
            auto &c = state.contact[f];
            c[0] = by_contact ? c[0] : std::max(c[0], field.contact);
            c[1] = by_contact ? std::min(c[1], field.contact) : c[1];
            state.contact_count[f][0] += by_contact ? 1.0 : 0.0;
            state.contact_count[f][1] += (r.sliver && !conductors) ? 1.0 : 0.0;
          }
          for (const auto &part : field.part)
          {
            PlacementField &pf = s.fields.emplace_back(part);
            if (conductors)
            {
              pf.groups.conductors = true;
              pf.amplitudes.clear(), pf.energies.clear(), pf.slot_energies.clear();
              pf.cell = 0.0;
            }
          }
        }
      }
      return;
    }
    if (!state.feet)
    {
      throw std::logic_error("the Maxwell serving state has no feet (MaxwellFeet)");
    }
    auto reads = ReadMaxwellChunk(state.walk, chunk.placements, chunk.located, chunk.walked,
                                  chunk.held, state.walls, state.fields, state.tau,
                                  *state.feet, state.t_um);
    // The chunk's shape (the wiring's: a member a placement, each a serving slot), checked
    // on every rank alike before the reads are kept (ruling WM-R66: no stop of one rank).
    bool defect =
        reads.size() != chunk.placements.size() || chunk.members.size() != reads.size();
    for (std::size_t p = 0; p < reads.size() && !defect; p++)
    {
      defect = chunk.members[p] >= serving.size();
    }
    Mpi::GlobalOr(1, &defect, state.walk.mesh.GetComm());
    if (defect)
    {
      throw std::logic_error("IDENTIFICATION v2 STOP in the Maxwell read: a chunk's reads, "
                             "members and serving slots are not one a placement");
    }
    for (std::size_t p = 0; p < reads.size(); p++)
    {
      auto &s = serving.at(chunk.members[p]);
      auto &r = reads[p];
      r.owner = chunk.placements.at(p).owner;
      if (s.by != ServedBy::kStoredModel)
      {
        continue;
      }
      if (!r.refusal.empty())
      {
        const bool unanchored = r.refusal.rfind(kNoSharedGroupWord, 0) == 0;
        s.by = unanchored ? ServedBy::kSectionUnanchored : ServedBy::kRaw;
        s.word = unanchored ? kNoSharedGroupWord : "STAMP";
      }
      else if (r.untiled > 0)
      {
        s.by = ServedBy::kSectionDrive, s.word = kDriveWord, s.drive += r.untiled;
      }
      // Every read kept (a refused or untiled one has no field: its feet's counts stay).
      state.reads[chunk.members[p]] = std::move(r);
    }
  };
}

MaxwellServedEnergies ServeMaxwellEnergies(mfem::ParMesh &mesh, const ServingRoute &route,
                                           const ServingPlan &plan,
                                           const StoreReadOptions &options,
                                           ServingRunSettings settings,
                                           MaxwellServingState &state)
{
  settings.models.walk.record_visits = true;  // the line pieces' cells (WM-R2 QM3)
  settings.models.walk.mirror_band = 0.0;     // a Maxwell field is not mirrored
  std::vector<const mfem::ParGridFunction *> parts;
  for (const MaxwellFieldParts &f : state.fields)
  {
    if (!f.re)
    {
      throw std::invalid_argument("ServeMaxwellEnergies: a field without its real part");
    }
    parts.push_back(f.re), parts.push_back(f.im);
  }
  if (parts.empty())
  {
    throw std::invalid_argument("ServeMaxwellEnergies: a Maxwell run of no field");
  }
  MaxwellSectionState sections;
  sections.t_um = settings.models.t_um;  // the readable contacts' 2 t (WM-R12 (1))
  state.t_um = settings.models.t_um;     // and the 3D walls' (WM-R13)
  MaxwellServedEnergies out;
  const SectionConsumer finish = [&](const SectionPass &pass)
  {
    out.scales =
        FinishMaxwellSections(sections, pass.applications, pass.stretches, pass.stations,
                              &state, state.fields.size(), mesh.GetComm(), &out.run_checks);
    std::string error;
    try
    {
      MaxwellRunEntries(out.run_checks, pass.held);
    }
    catch (const std::exception &e)
    {
      error = std::string(e.what()) + "\n";
    }
    StopOnAnyRank(mesh.GetComm(), error);
  };
  out.served = ServeEnergies(mesh, route, plan, options, {}, {}, settings,
                             MaxwellChunkConsumer(state), parts.size(), finish, parts,
                             MaxwellSectionIntegrand(sections), state.placing);
  out.read_bytes = MaxwellReadBytes(state.reads, sections);  // M1 MAJOR-1's law
  return out;
}

}  // namespace palace::identv2
