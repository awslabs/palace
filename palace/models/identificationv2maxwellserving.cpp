// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2maxwellserving.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string>
#include <tuple>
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
// first), ordered by (triangle, segment, t0, t1, holder), `values` 2 nf a piece beside
// them, `foot` its feet (ReadMaxwellFeet).
MaxwellPlacementRead ReadPlacement(const StoredBuild &build,
                                   const MaxwellHeldWall &held_wall,
                                   const Placement &placement, std::int64_t first,
                                   std::span<const LinePiece> pieces,
                                   std::span<const double> values, std::size_t nf,
                                   const MaxwellFootRead &foot)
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
  const std::size_t ne = wall.edge_owner.size(), w = 2 * nf;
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
        const double re = values[w * k + 2 * f], im = values[w * k + 2 * f + 1];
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
        for (const auto &slot : p.slot_energies)  // the inner vectors (MINOR-4)
        {
          b += BytesOf(slot);
        }
      }
    }
  }
  return b + MaxwellStationBytes(sections);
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
  const mfem::ParFiniteElementSpace *fes =
      fields[0].re ? fields[0].re->ParFESpace() : nullptr;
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
  const auto rule = GaussLegendre(LineGaussCount(fes->GetMaxElementOrder()));
  mfem::Array<int> vdofs;
  mfem::DofTransformation doftrans;
  mfem::Vector part, value(3);
  mfem::DenseMatrix vshape, local;
  for (std::size_t i = 0; i < pieces.size(); i++)
  {
    const auto &piece = pieces[i];
    const LineSegment segment = segment_of(i);
    const double d[3] = {segment.p1[0] - segment.p0[0], segment.p1[1] - segment.p0[1],
                         segment.p1[2] - segment.p0[2]};
    // The cell's local dofs of every field part once a piece (a real field's Im: 0).
    const mfem::FiniteElement &fe = *fes->GetFE(piece.element);
    const int dof = fe.GetDof();
    fes->GetElementVDofs(piece.element, vdofs, doftrans);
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
    vshape.SetSize(dof, 3);
    mfem::ElementTransformation &T = *fes->GetElementTransformation(piece.element);
    for (const auto &point : PieceGaussPoints(mesh, piece, segment, rule))
    {
      T.SetIntPoint(&point.ip);
      fe.CalcVShape(T, vshape);
      for (int c = 0; c < 2 * static_cast<int>(nf); c++)
      {
        const mfem::Vector column(local.GetColumn(c), dof);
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
  return values;
}

namespace
{

// A piece's segment from its visit's placed vertices (`visits`, ordered by (owner,
// triangle): LineSegmentsOf); a piece with no visit of its triangle is a defect.
LineSegment VisitSegment(WalkMesh &walk, std::span<const WalkVisit> visits,
                         const LinePiece &piece, double tau)
{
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
  return LineSegmentsOf(t, walk.lattice, tau)[piece.segment];
}

// THE ONE BODY OF A PIECE'S INTEGRALS ON A CELL OF ONE INVERSE JACOBIAN (never inlined:
// the cell's rank and a rank that helps it run this code on the same numbers): per point
// (x y z weight) CalcVShape(ip, reference) and Mult(reference, inverse, vshape), mfem's
// CalcVShape(T, shape) of a Nedelec element; then per part c out[c] += weight (vshape^T
// local[:, c]) . d: IntegrateSegmentPieces' arithmetic.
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
    ip.Set(points[4 * g], points[4 * g + 1], points[4 * g + 2], points[4 * g + 3]);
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

// THE CELL OF A RUN OF PIECES (the pieces come triangle after triangle, a triangle's mostly
// in one cell): its element, its local dofs of every field part (a real field's Im: 0, as
// IntegrateSegmentPieces forms them) and its transformation; `inverse` its inverse Jacobian
// at the first point asked. Exact(points): that inverse is, to the bit, the one at every
// point of a piece (a piece of a cell whose Jacobian varies is never exact).
struct HeldCell
{
  mfem::ParMesh &mesh;
  const mfem::ParFiniteElementSpace &fes;
  std::span<const MaxwellFieldParts> fields;
  int element = -1, dof = 0;
  const mfem::FiniteElement *fe = nullptr;
  mfem::IsoparametricTransformation T;
  mfem::DenseMatrix local, inverse;
  bool inverse_set = false;
  mfem::Array<int> vdofs;
  mfem::DofTransformation doftrans;
  mfem::Vector part;
  void Hold(int e);
  bool Exact(const std::vector<LinePoint> &points);
};

void HeldCell::Hold(int e)
{
  if (e == element)
  {
    return;
  }
  element = e, fe = fes.GetFE(e), dof = fe->GetDof(), inverse_set = false;
  fes.GetElementVDofs(e, vdofs, doftrans);
  local.SetSize(dof, static_cast<int>(2 * fields.size()));
  local = 0.0;
  for (std::size_t f = 0; f < fields.size(); f++)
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
}

bool HeldCell::Exact(const std::vector<LinePoint> &points)
{
  for (const auto &point : points)
  {
    T.SetIntPoint(&point.ip);
    const mfem::DenseMatrix &J = T.InverseJacobian();
    if (!inverse_set)
    {
      inverse = J, inverse_set = true;
    }
    if (J.Height() != 3 || J.Width() != 3 || inverse.Height() != 3 ||
        inverse.Width() != 3 ||
        std::memcmp(J.Data(), inverse.Data(), 9 * sizeof(double)) != 0)
    {
      return false;
    }
  }
  return !points.empty();
}

// THE INTEGRALS OF ONE PIECE ON ITS CELL'S RANK into `out` (2 x fields, zero before): the
// one body where its cell is the space's tetrahedron `tet` and Exact, else
// IntegrateSegmentPieces on the piece alone (mfem's CalcVShape(T, shape) either way).
struct PieceScratch
{
  mfem::DenseMatrix reference, vshape;
  mfem::Vector value;
  std::vector<double> packed;
};
void OwnPiece(HeldCell &cell, std::span<const LinePiece> pieces, std::size_t i,
              const LineSegment &segment, const GaussLegendreRule &rule,
              const mfem::FiniteElement *tet, PieceScratch &s, double *out)
{
  const auto points = PieceGaussPoints(cell.mesh, pieces[i], segment, rule);
  cell.Hold(pieces[i].element);
  if (cell.fe == tet && cell.Exact(points))
  {
    const double d[3] = {segment.p1[0] - segment.p0[0], segment.p1[1] - segment.p0[1],
                         segment.p1[2] - segment.p0[2]};
    PackPoints(points, s.packed);
    s.reference.SetSize(cell.dof, 3), s.vshape.SetSize(cell.dof, 3), s.value.SetSize(3);
    AffinePieceIntegrals(*cell.fe, cell.inverse, cell.local, d, s.packed.data(),
                         static_cast<int>(points.size()), s.reference, s.vshape, s.value,
                         out);
    return;
  }
  const auto v = IntegrateSegmentPieces(cell.mesh, pieces.subspan(i, 1), cell.fields,
                                        [&](std::size_t) { return segment; });
  std::copy(v.begin(), v.end(), out);
}

// A PACKET: {dof, parts, points a piece, cells, pieces}; a cell: its inverse Jacobian (9)
// and local dofs (dof x parts); a piece: its cell's place, d (3), its points (4 each).
constexpr std::size_t kPacketHead = 5;

// A transfer's slice [first, last) of a giving rank packed for `helper` into `packet`; a
// piece whose cell is not the tetrahedron `tet` with one inverse Jacobian to the bit at its
// points is integrated here (OwnPiece), written and kept in `here`.
LevelledPacket PackSlice(HeldCell &cell, std::span<const LinePiece> pieces,
                         std::size_t first, std::size_t last, int helper,
                         const std::function<LineSegment(std::size_t)> &segment_of,
                         const GaussLegendreRule &rule, const mfem::FiniteElement &tet,
                         PieceScratch &s, std::vector<double> &values,
                         std::vector<std::uint8_t> &written, std::vector<double> &packet)
{
  const std::size_t parts = 2 * cell.fields.size(), G = rule.x.size();
  const std::size_t a_cell = 9 + static_cast<std::size_t>(tet.GetDof()) * parts;
  LevelledPacket sent{helper, first, last, {}};
  std::vector<double> cells, body;
  std::map<int, std::size_t> slot;  // an element's latest place among the packet's cells
  for (std::size_t i = first; i < last; i++)
  {
    const LineSegment segment = segment_of(i);
    const auto points = PieceGaussPoints(cell.mesh, pieces[i], segment, rule);
    cell.Hold(pieces[i].element);
    if (cell.fe != &tet || points.size() != G || !cell.Exact(points))
    {
      OwnPiece(cell, pieces, i, segment, rule, &tet, s, &values[parts * i]);
      written[i]++, sent.here.push_back(i);
      continue;
    }
    auto at = slot.find(pieces[i].element);
    if (at == slot.end() || std::memcmp(cells.data() + a_cell * at->second,
                                        cell.inverse.Data(), 9 * sizeof(double)) != 0)
    {  // a new cell, or one whose inverse differs from its earlier entry's
      at = slot.insert_or_assign(pieces[i].element, cells.size() / a_cell).first;
      cells.insert(cells.end(), cell.inverse.Data(), cell.inverse.Data() + 9);
      cells.insert(cells.end(), cell.local.Data(), cell.local.Data() + (a_cell - 9));
    }
    PackPoints(points, s.packed);
    body.insert(body.end(), {static_cast<double>(at->second), segment.p1[0] - segment.p0[0],
                             segment.p1[1] - segment.p0[1], segment.p1[2] - segment.p0[2]});
    body.insert(body.end(), s.packed.begin(), s.packed.end());
  }
  packet = {static_cast<double>(tet.GetDof()), static_cast<double>(parts),
            static_cast<double>(G), static_cast<double>(cells.size() / a_cell),
            static_cast<double>(last - first - sent.here.size())};
  packet.insert(packet.end(), cells.begin(), cells.end());
  packet.insert(packet.end(), body.begin(), body.end());
  return sent;
}

}  // namespace

std::vector<double> IntegrateLinePieces(WalkMesh &walk, std::span<const LinePiece> pieces,
                                        std::span<const WalkVisit> visits,
                                        std::span<const MaxwellFieldParts> fields,
                                        double tau)
{
  const auto segment_of = [&](std::size_t i)
  { return VisitSegment(walk, visits, pieces[i], tau); };
  return IntegrateSegmentPieces(walk.mesh, pieces, fields, segment_of);
}

LevelPlan PlanLevelling(std::span<const std::int64_t> load,
                        std::span<const double> piece_bytes, double round_bytes)
{
  LevelPlan plan;
  const auto P = static_cast<std::int64_t>(load.size());
  if (P == 0 || piece_bytes.size() != load.size())
  {
    return plan;
  }
  const std::int64_t total = std::accumulate(load.begin(), load.end(), std::int64_t{0});
  plan.target = (total + P - 1) / P;
  std::size_t h = 0;  // the helper with room, and its room
  const auto room_of = [&](std::size_t r)
  { return std::max<std::int64_t>(0, plan.target - load[r]); };
  while (h < load.size() && room_of(h) == 0)
  {
    h++;
  }
  std::int64_t room = (h < load.size()) ? room_of(h) : 0;
  for (std::size_t g = 0; g < load.size(); g++)
  {
    for (std::int64_t first = plan.target; first < load[g] && h < load.size();)
    {
      const std::int64_t n = std::min(load[g] - first, room);
      plan.transfers.push_back({static_cast<int>(g), static_cast<int>(h), first, n, 0});
      first += n, room -= n;
      while (room == 0 && h < load.size())
      {
        h++, room = (h < load.size()) ? room_of(h) : 0;
      }
    }
  }
  std::map<int, std::int64_t> of_giver,
      of_helper;  // the transfers a rank gives or helps in
  for (const auto &t : plan.transfers)
  {
    of_giver[t.giver]++, of_helper[t.helper]++;
  }
  for (auto &t : plan.transfers)
  {
    const auto share =
        static_cast<double>(std::max(of_giver[t.giver], of_helper[t.helper]));
    const double b = piece_bytes[static_cast<std::size_t>(t.giver)] * share;
    const bool bounded = round_bytes > 0.0 && std::isfinite(round_bytes) && b > 0.0;
    const double s = bounded ? std::floor(round_bytes / b) : static_cast<double>(t.count);
    t.slice = std::max<std::int64_t>(
        1, static_cast<std::int64_t>(std::min(s, static_cast<double>(t.count))));
    plan.rounds = std::max(plan.rounds, (t.count + t.slice - 1) / t.slice);
  }
  return plan;
}

std::vector<double> HelpPieces(const mfem::FiniteElement &tet,
                               std::span<const double> packet, std::size_t most,
                               std::size_t parts, std::size_t G)
{
  const auto refuse = [](const char *why)
  {
    return std::logic_error(
        std::string("IDENTIFICATION v2 STOP in the Maxwell line "
                    "integrals: a packet of line pieces does not read (") +
        why + ")");
  };
  const std::size_t rest = (packet.size() >= kPacketHead) ? packet.size() - kPacketHead : 0;
  const auto count = [&](double x, double bound)  // a header's count: a whole number
  {
    if (!(x >= 0.0 && x <= bound && x == std::floor(x)))
    {
      throw refuse("its header");
    }
    return static_cast<std::size_t>(x);
  };
  if (packet.size() < kPacketHead)
  {
    throw refuse("cut short");
  }
  const double most_rest = static_cast<double>(rest);
  const auto dof = static_cast<std::size_t>(tet.GetDof());
  if (tet.GetDim() != 3 || parts == 0 || G == 0 || packet[0] != static_cast<double>(dof) ||
      packet[1] != static_cast<double>(parts) || packet[2] != static_cast<double>(G))
  {
    throw refuse("its header's dofs, field parts or rule are not this rank's");
  }
  const std::size_t cells = count(packet[3], most_rest),
                    pieces = count(packet[4], most_rest);
  const std::size_t a_cell = 9 + dof * parts, a_piece = 4 + 4 * G;
  if (cells > rest / a_cell || pieces > (rest - cells * a_cell) / a_piece ||
      rest != cells * a_cell + pieces * a_piece)
  {
    throw refuse("its size is not its header's");
  }
  if (pieces > most)
  {
    throw refuse("more pieces than its round's slice");
  }
  std::vector<double> out(parts * pieces, 0.0);
  mfem::DenseMatrix reference(static_cast<int>(dof), 3), vshape(static_cast<int>(dof), 3);
  mfem::Vector value(3);
  const double *cell0 = packet.data() + kPacketHead, *piece0 = cell0 + cells * a_cell;
  for (std::size_t q = 0; q < pieces; q++)
  {
    const double *p = piece0 + q * a_piece;
    const std::size_t k = count(p[0], most_rest);
    if (k >= cells)
    {
      throw refuse("a piece names no cell of the packet");
    }
    double *c = const_cast<double *>(cell0 + k * a_cell);  // read only below
    const mfem::DenseMatrix inverse(c, 3, 3);
    const mfem::DenseMatrix local(c + 9, static_cast<int>(dof), static_cast<int>(parts));
    AffinePieceIntegrals(tet, inverse, local, p + 1, p + 4, static_cast<int>(G), reference,
                         vshape, value, &out[parts * q]);
  }
  return out;
}

void PutLevelledValues(std::span<double> values, std::span<std::uint8_t> written,
                       std::size_t parts, const LevelledPacket &packet,
                       std::span<const double> got)
{
  const std::string stop = "IDENTIFICATION v2 STOP in the Maxwell line integrals: ";
  const std::size_t n = packet.last - packet.first, kept = packet.here.size();
  if (packet.first > packet.last || packet.last > written.size() ||
      values.size() != parts * written.size() || kept > n ||
      got.size() != parts * (n - kept))
  {
    throw std::logic_error(stop + "a helping rank's values are not its packet's pieces");
  }
  std::size_t q = 0, h = 0;
  for (std::size_t i = packet.first; i < packet.last; i++)
  {
    if (h < kept && packet.here[h] == i)
    {
      h++;
      continue;
    }
    if (q == n - kept || written[i]++ != 0)
    {
      throw std::logic_error(stop + "a value given to no slot or to two");
    }
    std::copy_n(got.begin() + static_cast<std::ptrdiff_t>(parts * q), parts,
                values.begin() + static_cast<std::ptrdiff_t>(parts * i));
    q++;
  }
  if (h != kept || q != n - kept)
  {
    throw std::logic_error(stop + "a value given to no slot or to two");
  }
}

void CheckLevelledSlots(std::span<const std::uint8_t> written)
{
  if (std::any_of(written.begin(), written.end(), [](std::uint8_t w) { return w != 1; }))
  {
    throw std::logic_error("IDENTIFICATION v2 STOP in the Maxwell line integrals: a value "
                           "given to no slot or to two");
  }
}

std::vector<double> IntegrateLinePiecesLevelled(WalkMesh &walk,
                                                std::span<const LinePiece> pieces,
                                                std::span<const WalkVisit> visits,
                                                std::span<const MaxwellFieldParts> fields,
                                                double tau, double packet_bytes,
                                                std::array<double, 4> *counts)
{
  MPI_Comm comm = walk.mesh.GetComm();
  const int P = Mpi::Size(comm), rank = Mpi::Rank(comm);
  const std::size_t parts = 2 * fields.size(), n = pieces.size();
  if (fields.empty())
  {
    return {};  // IntegrateLinePieces' answer (the batch's fields: every rank alike)
  }
  const std::string stop = "IDENTIFICATION v2 STOP in the Maxwell line integrals: ";
  std::string error;  // this rank's first defect, told on every rank after the collectives
  double worked = 0.0;  // this rank's own seconds: its guarded work, no collective
  const auto fallible = [&error, &worked](const auto &work)
  {
    const auto t0 = std::chrono::steady_clock::now();
    try
    {
      if (error.empty())
      {
        work();
      }
    }
    catch (const std::exception &e)
    {
      error = e.what();
    }
    worked += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  };
  // THE SPACE (IntegrateSegmentPieces' own check, on no piece), its tetrahedron and rule;
  // this rank's pieces, a piece's packet bytes at most, the round's bytes; its values and
  // each slot's writes (once at the end).
  std::unique_ptr<HeldCell> cell;
  const mfem::FiniteElement *tet = nullptr;
  GaussLegendreRule rule;
  std::vector<double> values;
  std::vector<std::uint8_t> written;
  std::array<double, 3> mine = {static_cast<double>(n), 0.0, packet_bytes};
  fallible(
      [&]
      {
        values.assign(parts * n, 0.0), written.assign(n, 0);
        IntegrateSegmentPieces(walk.mesh, {}, fields,
                               [](std::size_t) { return LineSegment{}; });
        const mfem::ParFiniteElementSpace &fes = *fields[0].re->ParFESpace();
        cell.reset(new HeldCell{walk.mesh, fes, fields});
        tet = fes.FEColl()->FiniteElementForGeometry(mfem::Geometry::TETRAHEDRON);
        rule = GaussLegendre(LineGaussCount(fes.GetMaxElementOrder()));
        const double G = static_cast<double>(rule.x.size());
        mine[1] = (tet == nullptr)
                      ? 0.0  // no packet: nothing is levelled
                      : 8.0 * (4.0 + 4.0 * G + 9.0 + tet->GetDof() * 1.0 * parts);
      });
  std::vector<double> all(3 * static_cast<std::size_t>(P));
  MPI_Allgather(mine.data(), 3, MPI_DOUBLE, all.data(), 3, MPI_DOUBLE, comm);
  std::vector<std::int64_t> load(static_cast<std::size_t>(P));
  std::vector<double> bytes(static_cast<std::size_t>(P));
  double round_bytes = all[2];  // the least over the ranks (alike on every rank)
  bool packs = true;            // every rank can pack (a rank with a defect cannot)
  for (std::size_t r = 0; r < load.size(); r++)
  {
    load[r] = static_cast<std::int64_t>(all[3 * r]), bytes[r] = all[3 * r + 1];
    round_bytes = std::min(round_bytes, all[3 * r + 2]), packs = packs && bytes[r] > 0.0;
  }
  LevelPlan plan;
  std::vector<LevelTransfer> gives, helps;  // this rank's, in the plan's order
  fallible(
      [&]
      {
        plan = packs ? PlanLevelling(load, bytes, round_bytes) : LevelPlan{};
        for (const auto &t : plan.transfers)
        {
          if (t.giver == rank)
          {
            gives.push_back(t);
          }
          if (t.helper == rank)
          {
            helps.push_back(t);
          }
        }
      });
  // THE RANKS AGREE BEFORE THE ROUNDS: a defect so far on any rank (the space, the values,
  // the plan) stops every rank here, named, before any round's exchange.
  StopOnAnyRank(comm, error);
  // ITS OWN PIECES: all but the given range [a, b) (the pieces beyond its target).
  const auto a = gives.empty() ? n : static_cast<std::size_t>(gives.front().first);
  const auto b =
      gives.empty() ? n : static_cast<std::size_t>(gives.back().first + gives.back().count);
  const std::size_t K = n - (b - a), R = static_cast<std::size_t>(plan.rounds);
  const auto slice_of = [](const LevelTransfer &t, std::size_t r)  // round r's [s0, s1)
  {
    const std::int64_t s0 = std::min(t.count, static_cast<std::int64_t>(r) * t.slice);
    return std::pair<std::size_t, std::size_t>(
        static_cast<std::size_t>(t.first + s0),
        static_cast<std::size_t>(t.first + std::min(t.count, s0 + t.slice)));
  };
  PieceScratch scratch;
  const std::function<LineSegment(std::size_t)> segment_of = [&](std::size_t i)
  { return VisitSegment(walk, visits, pieces[i], tau); };
  const auto own = [&](std::size_t j0, std::size_t j1)  // own pieces j0..j1, in order
  {
    fallible(
        [&]
        {
          for (std::size_t j = j0; j < j1; j++)
          {
            const std::size_t i = (j < a) ? j : j - a + b;
            OwnPiece(*cell, pieces, i, segment_of(i), rule, tet, scratch,
                     &values[parts * i]);
            written[i]++;
          }
        });
  };
  double given = 0.0, helped = 0.0;
  if (R == 0)
  {
    own(0, K);
  }
  // ROUND r: the giving ranks' slices packed and sent; every rank its own pieces' r-th
  // part, then the packets it got (each freed once integrated); the values back once.
  std::vector<LevelledPacket> sent;
  std::vector<std::vector<double>> back(static_cast<std::size_t>(P));  // helped, by giver
  for (std::size_t r = 0; r < R; r++)
  {
    std::vector<std::vector<double>> to(static_cast<std::size_t>(P));
    for (const auto &t : gives)
    {
      const auto [s0, s1] = slice_of(t, r);
      fallible(
          [&]
          {
            if (s0 < s1)
            {
              sent.push_back(PackSlice(*cell, pieces, s0, s1, t.helper, segment_of, rule,
                                       *tet, scratch, values, written,
                                       to[static_cast<std::size_t>(t.helper)]));
              given += static_cast<double>(s1 - s0 - sent.back().here.size());
            }
          });
    }
    auto got = Exchange(std::move(to), comm);
    own(K * r / R, K * (r + 1) / R);
    for (const auto &t : helps)
    {
      const auto [s0, s1] = slice_of(t, r);
      auto &packet = got[static_cast<std::size_t>(t.giver)];
      fallible(
          [&]
          {
            if (packet.empty())
            {
              return;  // a giving rank's own defect: told by it
            }
            if (s0 == s1)
            {
              throw std::logic_error(stop + "a packet of line pieces does not read (a "
                                            "packet beyond its transfer's rounds)");
            }
            const auto out = HelpPieces(*tet, packet, s1 - s0, parts, rule.x.size());
            auto &kept = back[static_cast<std::size_t>(t.giver)];
            kept.insert(kept.end(), out.begin(), out.end());
            helped += static_cast<double>(out.size() / parts);
          });
      std::vector<double>().swap(packet);
    }
    for (const auto &left : got)  // a packet from a rank that gives this one none
    {
      fallible(
          [&]
          {
            if (!left.empty())
            {
              throw std::logic_error(stop + "a packet of line pieces does not read (from "
                                            "no giving rank of this one)");
            }
          });
    }
  }
  if (R > 0)
  {
    const auto returned = Exchange(std::move(back), comm);
    std::vector<std::size_t> at(static_cast<std::size_t>(P), 0);  // values read a helper
    for (const auto &packet : sent)
    {
      fallible(
          [&]
          {
            const auto &v = returned.at(static_cast<std::size_t>(packet.helper));
            const std::size_t k = parts * (packet.last - packet.first - packet.here.size());
            auto &o = at[static_cast<std::size_t>(packet.helper)];
            if (k > v.size() - o)
            {
              throw std::logic_error(stop + "a helping rank's values are not its packet's "
                                            "pieces");
            }
            PutLevelledValues(values, written, parts, packet,
                              std::span<const double>(v).subspan(o, k));
            o += k;
          });
    }
    for (std::size_t h = 0; h < at.size(); h++)
    {
      fallible(
          [&]
          {
            if (at[h] != returned[h].size())
            {
              throw std::logic_error(stop + "a helping rank's values are not its packets' "
                                            "pieces");
            }
          });
    }
  }
  fallible([&] { CheckLevelledSlots(written); });
  if (counts != nullptr)
  {
    *counts = {static_cast<double>(n), given, helped, worked};
  }
  StopOnAnyRank(comm, error);
  return values;
}

std::vector<MaxwellPlacementRead> ReadMaxwellChunk(
    WalkMesh &walk, const std::vector<Placement> &placements, const LocatedWalls &located,
    const WalkedWalls &walked, const HeldEntries &held, MaxwellHeldWalls &walls,
    std::span<const MaxwellFieldParts> fields, double tau, const MaxwellFeet &feet,
    double t_um, ChunkRounds *rounds, double packet_bytes)
{
  MPI_Comm comm = walk.mesh.GetComm();
  const std::size_t nf = fields.size();
  std::string error;
  std::vector<LinePiece> local;
  std::vector<double> values;
  auto lap = std::chrono::steady_clock::now();  // the stage's parts (log only)
  const auto part = [&](std::size_t k)
  {
    const auto now = std::chrono::steady_clock::now();
    if (rounds != nullptr)
    {
      rounds->seconds.at(k) += std::chrono::duration<double>(now - lap).count();
    }
    lap = now;
  };
  const auto waited = [&](std::size_t k, double own = 0.0)  // a named wait (log only)
  {
    const auto now = std::chrono::steady_clock::now();
    if (rounds != nullptr)
    {
      rounds->waits.at(k) += std::chrono::duration<double>(now - lap).count() - own;
    }
    lap = now;
  };
  try
  {
    local = ClipVisitedLines(walk, walked.visits, tau);
  }
  catch (const std::exception &e)
  {
    error = e.what(), local.clear();
  }
  part(5);
  StopOnAnyRank(comm, error);
  waited(1);
  std::array<double, 4> counted = {0.0, 0.0, 0.0, 0.0};  // held, given, helped; seconds
  values =
      IntegrateLinePiecesLevelled(walk, local, walked.visits, fields, tau, packet_bytes,
                                  &counted);  // collective: its defects stop every rank
  waited(0, counted[3]);  // its wall less its own seconds (counted[3]): the waits
  std::vector<double> carried;
  if (rounds != nullptr)
  {
    rounds->pieces += counted[0], rounds->given += counted[1], rounds->helped += counted[2];
    rounds->seconds.at(6) += counted[3];
  }
  const auto owned =
      GatherLinePieces(local, values, static_cast<int>(2 * nf), comm, carried);
  part(7);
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
  part(8);
  StopOnAnyRank(comm, error);
  waited(1);
  const auto foot = ReadMaxwellFeet(walk, placements, located, held, wall_of, fields, feet);
  part(8);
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
      out[p] = ReadPlacement(
          build, HeldWall(held, placements[p].build, walls, t_um), placements[p], first,
          std::span<const LinePiece>(owned).subspan(a, b - a),
          std::span<const double>(carried).subspan(2 * nf * a, 2 * nf * (b - a)), nf,
          foot[p]);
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
  part(9);
  StopOnAnyRank(comm, error);
  waited(1);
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
        "are not one a field, or its booked flags not one a read and part");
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
                                             MPI_Comm comm)
{
  std::vector<double> local;
  for (const auto &r : reads)
  {
    for (std::size_t f = 0; r.owner >= 0 && f < r.fields.size(); f++)
    {
      const auto &x = r.fields[f];
      const double own = (x.own_scale > 0.0) ? x.read.reading / x.own_scale
                                             : MaxwellRunCheck::kNaN;  // no scale: unread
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
      const std::size_t F = state.fields.size();
      // this rank's booked flags (empty: every read at every part)
      const std::span<const std::uint8_t> booked =
          state.placing ? std::span<const std::uint8_t>(state.placing->block)
                        : std::span<const std::uint8_t>();
      const auto at = [&](std::size_t i, std::size_t f)
      { return booked.empty() || booked[i * 2 * F + 2 * f] != 0; };
      state.amax = FinishMaxwellReads(state.reads, F, state.walk.mesh.GetComm(), booked);
      state.contact_count.assign(F, {0.0, 0.0});
      state.contact.assign(F, {0.0, std::numeric_limits<double>::infinity()});
      state.unread.assign(F, {0.0, 0.0});
      std::vector<std::int64_t> conductors_at;  // (OwnerList row, field) pairs: MAJOR-2
      for (std::size_t i = 0; i < serving.size(); i++)
      {
        auto &s = serving[i];
        const auto &r = state.reads[i];
        for (std::size_t f = 0; f < F; f++)  // WR-R50's count, at its booked fields
        {
          state.unread[f][0] += at(i, f) ? static_cast<double>(s.unread_contacts) : 0.0;
          state.unread[f][1] += (at(i, f) && s.unread_contacts > 0) ? 1.0 : 0.0;
        }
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
          auto &c = state.contact[f];
          if (at(i, f))  // the counts and the runs' fields at its booked fields alone
          {
            c[0] = by_contact ? c[0] : std::max(c[0], field.contact);
            c[1] = by_contact ? std::min(c[1], field.contact) : c[1];
            state.contact_count[f][0] += by_contact ? 1.0 : 0.0;
            state.contact_count[f][1] += (r.sliver && !conductors) ? 1.0 : 0.0;
          }
          if (conductors && at(i, f))
          {
            conductors_at.insert(conductors_at.end(),
                                 {r.owner, static_cast<std::int64_t>(f)});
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
      const auto all = Mpi::AllgatherLarge(conductors_at, state.walk.mesh.GetComm());
      state.conductors_at.clear();
      for (std::size_t k = 0; k + 1 < all.size(); k += 2)
      {
        state.conductors_at.emplace_back(all[k], all[k + 1]);
      }
      std::sort(state.conductors_at.begin(), state.conductors_at.end());
      return;
    }
    if (!state.feet)
    {
      throw std::logic_error("the Maxwell serving state has no feet (MaxwellFeet)");
    }
    // A round's line-piece packets within the chunk's bytes (its stored triangles by the
    // walls' byte law at the batch's parts: Re and Im of every field).
    const double packet_bytes =
        static_cast<double>(chunk.triangle_budget) *
        (kChunkBytesLines.once + kChunkBytesLines.a_part * 2.0 * state.fields.size());
    auto reads = ReadMaxwellChunk(state.walk, chunk.placements, chunk.located, chunk.walked,
                                  chunk.held, state.walls, state.fields, state.tau,
                                  *state.feet, state.t_um, chunk.rounds, packet_bytes);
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

std::function<void()> MaxwellWallsRelease(MaxwellServingState &state)
{
  return [&state]() noexcept { state.walls.clear(); };
}

std::map<std::int64_t, std::int64_t>
MaxwellRowsOfRuns(const ServingPlan &plan, const ServingRoute &route, MPI_Comm comm)
{
  std::vector<std::int64_t> pairs;  // (run, OwnerList row) a 3D-served stretch: 16 bytes
  std::string error;
  try
  {
    for (const auto &s : plan.stretches)  // the root's plan (empty elsewhere)
    {
      if (s.by == ServedBy::kStoredModel)
      {
        pairs.insert(pairs.end(),
                     {s.run, route.owner_row.at(static_cast<std::size_t>(s.owner))});
      }
    }
  }
  catch (const std::exception &e)
  {
    error = std::string("the 3D owners' runs: ") + e.what() + "\n";
  }
  StopOnAnyRank(comm, error);
  auto n = static_cast<std::int64_t>(pairs.size());
  Mpi::Broadcast(1, &n, 0, comm);
  pairs.resize(static_cast<std::size_t>(n));
  Mpi::BroadcastLarge(n, pairs.data(), 0, comm);
  std::map<std::int64_t, std::int64_t> row_of_run;
  for (std::size_t k = 0; k + 1 < pairs.size(); k += 2)
  {
    if (pairs[k + 1] >= 0)
    {
      row_of_run.emplace(pairs[k], pairs[k + 1]);
    }
  }
  return row_of_run;
}

// Per application of the section pass, per field: 1 where its run is of that field's own
// pass (the wiring's fallback set): a section home's or NOT-BUILT owner's run at every
// field; a 3D owner's run (`row_of_run`: its OwnerList row) at its CONDUCTORS fields where
// it has one, else at every field.
std::vector<std::vector<char>>
PassOfFields(const std::map<std::int64_t, std::int64_t> &row_of_run,
             const SectionPass &pass, const MaxwellServingState &state, std::size_t F)
{
  std::vector<std::vector<char>> out;
  for (const auto &app : pass.applications)
  {
    auto &in = out.emplace_back(F, 1);
    const auto s = (app.stretch < pass.stretches.size())
                       ? row_of_run.find(pass.stretches[app.stretch].owner)  // the run
                       : row_of_run.end();
    const auto &at = state.conductors_at;
    const std::int64_t row = (s == row_of_run.end()) ? -1 : s->second;
    const auto lo =
        std::lower_bound(at.begin(), at.end(), std::make_pair(row, std::int64_t(0)));
    for (std::size_t f = 0; row >= 0 && lo != at.end() && lo->first == row && f < F; f++)
    {
      in[f] =
          std::binary_search(lo, at.end(), std::make_pair(row, std::int64_t(f))) ? 1 : 0;
    }
  }
  return out;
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
  settings.models_given_back = MaxwellWallsRelease(state);
  MaxwellServedEnergies out;
  const auto row_of_run = MaxwellRowsOfRuns(plan, route, mesh.GetComm());  // F4, MINOR-D
  out.walls =
      std::make_shared<WallsCensus>(mesh, settings.R_um, settings.models.length_scale);
  const SectionConsumer finish = [&](const SectionPass &pass)
  {
    std::string error;
    std::vector<std::vector<char>> in_pass;  // MAJOR-2 of the re-check: a field alone
    try
    {
      in_pass = PassOfFields(row_of_run, pass, state, state.fields.size());
    }
    catch (const std::exception &e)
    {
      error = std::string("the section runs' passes: ") + e.what() + "\n";
    }
    StopOnAnyRank(mesh.GetComm(), error);
    out.scales = FinishMaxwellSections(sections, pass.applications, pass.stretches,
                                       pass.stations, &state, state.fields.size(),
                                       mesh.GetComm(), &out.run_checks, in_pass);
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
                             out.walls->Placements(MaxwellChunkConsumer(state)),
                             parts.size(), out.walls->Sections(finish), parts,
                             MaxwellSectionIntegrand(sections), state.placing);
  out.read_bytes = MaxwellReadBytes(state.reads, sections);  // M1 MAJOR-1's law
  return out;
}

}  // namespace palace::identv2
