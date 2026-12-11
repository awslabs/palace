// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// The walk of the ruled projection form through the device mesh (design note 19.4, 19.8,
// 19.9): MFEM's face tables, the starts, the exchange rounds, the points held by none, the
// evaluation. This unit is compiled as the operator's unit is (contraction on, not among
// Identification v2's contraction-off units): it calls the surface-response locator, whose
// inline bodies keep one compiled form. Every decision is the contraction-off unit's exact
// test on data (identificationv2walk.cpp); no decision reads a rank, an element number or
// the order of the visits.

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include "models/identificationv2servingenergies.hpp"
#include "models/identificationv2walk.hpp"
#include "models/identificationv2walkmeshtables.hpp"
#include "models/surfaceresponseidentification.hpp"
#include "models/surfaceresponselocator.hpp"
#include "models/surfaceresponsemirror.hpp"
#include "utils/communication.hpp"
#include "utils/geodata.hpp"

namespace palace::identv2
{

Point3 WalkVertex(const mfem::Mesh &mesh, int v)
{
  // The node itself where the mesh has Nodes (the vertex array is MFEM's average over a
  // rank's local cells, SetVerticesFromNodes).
  return palace::mesh::GetVertexCoordinates(mesh, v);
}

std::vector<std::array<Point3, 4>> FaceNeighbourCorners(mfem::ParMesh &mesh)
{
  // With Nodes MFEM never writes face_nbr_vertices (ParMesh::ExchangeFaceNbrNodes; NCMesh
  // keeps no coordinates then): the Nodes' face-neighbour data, each sender's own values at
  // the vdofs of the cells it sends ([component][dof]; an H1 cell's vertex dofs first).
  mesh.ExchangeFaceNbrData();
  auto *nodes = dynamic_cast<mfem::ParGridFunction *>(mesh.GetNodes());
  MFEM_VERIFY(
      !mesh.GetNodes() || (nodes && !nodes->FESpace()->IsDGSpace()),
      "The ruled projection form walks a mesh with continuous parallel Nodes only!");
  if (nodes)
  {
    nodes->ExchangeFaceNbrData();
  }
  std::vector<std::array<Point3, 4>> corners(mesh.GetNFaceNeighborElements());
  mfem::Array<int> vdofs;
  for (int g = 0; g < static_cast<int>(corners.size()); g++)
  {
    const auto *element = mesh.face_nbr_elements[g];
    MFEM_VERIFY(element->GetGeometryType() == mfem::Geometry::TETRAHEDRON,
                "The ruled projection form walks tetrahedral cells only!");
    if (nodes)
    {
      nodes->ParFESpace()->GetFaceNbrElementVDofs(g, vdofs);
    }
    const int n = nodes ? vdofs.Size() / nodes->FESpace()->GetVDim() : 0;
    for (int k = 0; k < 4; k++)
    {
      for (int d = 0; d < 3; d++)
      {
        corners[g][k][d] = nodes ? nodes->FaceNbrData()(vdofs[d * n + k])
                                 : mesh.face_nbr_vertices[element->GetVertices()[k]](d);
      }
    }
  }
  return corners;
}

// One all-to-all of double records (identificationv2walkmeshtables.hpp).
std::vector<std::vector<double>> Exchange(std::vector<std::vector<double>> to,
                                          MPI_Comm comm)
{
  const int size = Mpi::Size(comm);
  std::vector<int> send(size), recv(size), sdispl(size + 1, 0), rdispl(size + 1, 0);
  for (int r = 0; r < size; r++)
  {
    send[r] = static_cast<int>(to[r].size());
    sdispl[r + 1] = sdispl[r] + send[r];
  }
  std::vector<double> packed;
  packed.reserve(sdispl[size]);
  for (int r = 0; r < size; r++)
  {
    packed.insert(packed.end(), to[r].begin(), to[r].end());
    std::vector<double>().swap(to[r]);
  }
  Mpi::Alltoall(1, send.data(), recv.data(), comm);
  for (int r = 0; r < size; r++)
  {
    rdispl[r + 1] = rdispl[r] + recv[r];
  }
  std::vector<double> got(rdispl[size]);
  Mpi::Alltoallv(packed.data(), send.data(), sdispl.data(), got.data(), recv.data(),
                 rdispl.data(), comm);
  std::vector<double>().swap(packed);
  std::vector<std::vector<double>> from(size);
  for (int r = 0; r < size; r++)
  {
    from[r].assign(got.begin() + rdispl[r], got.begin() + rdispl[r + 1]);
  }
  return from;
}

Point3 WalkMesh::Vertex(int v) const
{
  return WalkVertex(mesh, v);
}

namespace
{

// The box of points (x y z each), and its extension by more.
void BoxOf(const std::vector<Point3> &points, Point3 &low, Point3 &high)
{
  low.fill(std::numeric_limits<double>::infinity());
  high.fill(-std::numeric_limits<double>::infinity());
  for (const auto &x : points)
  {
    for (int d = 0; d < 3; d++)
    {
      low[d] = std::min(low[d], x[d]);
      high[d] = std::max(high[d], x[d]);
    }
  }
}

}  // namespace

WalkMesh::WalkMesh(mfem::ParMesh &mesh_) : mesh(mesh_)
{
  MFEM_VERIFY(mesh.Dimension() == 3 && mesh.SpaceDimension() == 3,
              "The ruled projection form walks a three-dimensional device mesh!");
  mesh.ExchangeFaceNbrData();
  std::vector<Point3> all(mesh.GetNV());
  for (int v = 0; v < mesh.GetNV(); v++)
  {
    all[v] = Vertex(v);
  }
  Point3 box_low, box_high;
  BoxOf(all, box_low, box_high);
  Mpi::GlobalMin(3, box_low.data(), mesh.GetComm());
  Mpi::GlobalMax(3, box_high.data(), mesh.GetComm());
  lattice = LatticeOfBox(box_low, box_high);
  const int ne = mesh.GetNE();
  low.resize(ne);
  high.resize(ne);
  mfem::Array<int> v;
  for (int e = 0; e < ne; e++)
  {
    MFEM_VERIFY(mesh.GetElementGeometry(e) == mfem::Geometry::TETRAHEDRON,
                "The ruled projection form walks tetrahedral cells only!");
    mesh.GetElementVertices(e, v);
    std::vector<Point3> corner;
    for (const int i : v)
    {
      corner.push_back(Vertex(i));
    }
    BoxOf(corner, low[e], high[e]);
  }
  // The ghost cells: their boxes (FaceNeighbourCorners), ranks and positions.
  ghost_corners = FaceNeighbourCorners(mesh);
  const int ng = mesh.GetNFaceNeighborElements();
  ghost_low.resize(ng);
  ghost_high.resize(ng);
  ghost_rank.resize(ng);
  ghost_slot.resize(ng);
  for (int fn = 0; fn < mesh.GetNFaceNeighbors(); fn++)
  {
    group_of_rank[mesh.GetFaceNbrRank(fn)] = fn;
    for (int g = mesh.face_nbr_elements_offset[fn];
         g < mesh.face_nbr_elements_offset[fn + 1]; g++)
    {
      ghost_rank[g] = mesh.GetFaceNbrRank(fn);
      ghost_slot[g] = g - mesh.face_nbr_elements_offset[fn];
      const auto &c = ghost_corners[g];
      BoxOf(std::vector<Point3>(c.begin(), c.end()), ghost_low[g], ghost_high[g]);
    }
  }
  // The nonconforming masters' slave faces (MFEM's face list, ghost faces included).
  std::map<int, std::vector<int>> slaves_of;
  if (mesh.ncmesh)
  {
    const auto &list = mesh.ncmesh->GetFaceList();
    for (const auto &m : list.masters)
    {
      for (int s = m.slaves_begin; s < m.slaves_end; s++)
      {
        if (list.slaves[s].index >= 0)
        {
          slaves_of[m.index].push_back(list.slaves[s].index);
        }
      }
    }
  }
  // Per cell and face (face k opposite corner k): a boundary face, the neighbour across a
  // conforming or slave face (a slave face reads its master's plane, design note 19.8 (2)),
  // or a master face's slaves' cells.
  using Location = mfem::Mesh::ElementLocation;
  const auto FaceOf = [&](const auto &side)
  {
    const auto &fv = mfem::Geometry::Constants<mfem::Geometry::TETRAHEDRON>::FaceVert;
    LatticeFace face;
    for (int i = 0; i < 3; i++)
    {
      const int c = fv[side.local_face_id][i];
      if (side.location == Location::Local)
      {
        mesh.GetElementVertices(side.index, v);
        face[i] = Corner(v[c]);
      }
      else
      {
        face[i] = lattice.Quantise(ghost_corners[side.index][c]);
      }
    }
    return face;
  };
  offsets.assign(1, 0);
  boundary.assign(ne, 0);
  master_of.assign(ne, {-1, -1, -1, -1});
  mfem::Array<int> faces, orientations;
  for (int e = 0; e < ne; e++)
  {
    mesh.GetElementFaces(e, faces, orientations);
    for (int k = 0; k < faces.Size(); k++)
    {
      const auto info = mesh.GetFaceInformation(faces[k]);
      const auto Add = [&](const auto &side)
      { neighbours.push_back({side.location != Location::Local, side.index}); };
      if (info.IsBoundary())
      {
        boundary[e] |= 1 << k;
      }
      else if (info.tag == mfem::Mesh::FaceInfoTag::MasterNonconforming)
      {
        for (const int s : slaves_of[faces[k]])
        {
          const auto slave = mesh.GetFaceInformation(s);
          const bool first =
              slave.element[0].location == Location::Local && slave.element[0].index == e;
          Add(slave.element[first ? 1 : 0]);
        }
      }
      else
      {
        const bool first =
            info.element[0].location == Location::Local && info.element[0].index == e;
        Add(info.element[first ? 1 : 0]);
        if (info.element[first ? 1 : 0].conformity ==
            mfem::Mesh::ElementConformity::Superset)
        {
          master_of[e][k] = static_cast<int>(masters.size());
          masters.push_back(CanonicalFace(FaceOf(info.element[first ? 1 : 0])));
        }
      }
    }
    offsets.push_back(static_cast<int>(neighbours.size()));
  }
}

const LatticeCell &WalkMesh::Cell(int e)
{
  if (cells.empty())
  {
    cells.resize(mesh.GetNE());
    made.assign(mesh.GetNE(), false);
  }
  if (!made[e])
  {
    mfem::Array<int> v;
    mesh.GetElementVertices(e, v);
    std::array<Lattice3, 4> corner;
    std::array<const LatticeFace *, 4> master;
    for (int k = 0; k < 4; k++)
    {
      corner[k] = Corner(v[k]);
      master[k] = (master_of[e][k] >= 0) ? &masters[master_of[e][k]] : nullptr;
    }
    cells[e] = LatticeCellOf(corner, master);
    made[e] = true;
  }
  return cells[e];
}

Lattice3 WalkMesh::CellKey(int e) const
{
  mfem::Array<int> v;
  mesh.GetElementVertices(e, v);
  Lattice3 key = {0, 0, 0};
  for (const int i : v)
  {
    const auto c = Corner(i);
    for (int d = 0; d < 3; d++)
    {
      key[d] += c[d];
    }
  }
  return key;
}

std::array<Point3, 3> WalkMesh::CanonicalVertices(int e, int k) const
{
  mfem::Array<int> v;
  mesh.GetElementVertices(e, v);
  std::array<Point3, 3> face = {Vertex(v[(k + 1) % 4]), Vertex(v[(k + 2) % 4]),
                                Vertex(v[(k + 3) % 4])};
  std::sort(face.begin(), face.end());
  return face;
}

int WalkMesh::LocalCellOf(int rank, int slot) const
{
  const auto it = group_of_rank.find(rank);
  MFEM_VERIFY(it != group_of_rank.end() &&
                  slot < mesh.send_face_nbr_elements.RowSize(it->second),
              "A walked triangle names a face-neighbour cell this rank does not send!");
  return mesh.send_face_nbr_elements.GetRow(it->second)[slot];
}

namespace
{

double Distance(const Point3 &x, const std::array<Point3, 3> &face)
{
  const auto c = ClosestPointOnTriangle(x, face[0], face[1], face[2]);
  return std::sqrt((x[0] - c[0]) * (x[0] - c[0]) + (x[1] - c[1]) * (x[1] - c[1]) +
                   (x[2] - c[2]) * (x[2] - c[2]));
}

// THE CRACK TEST (design note 19.8 (7)) of this rank's points: a point within tau of a
// cracked boundary face of any rank (the distance to the face's canonical triangle) is ON A
// CRACK. Each rank's cracked faces' box, expanded by tau, is gathered; a point is asked of
// every rank whose box holds it, which reads its cells whose boxes, expanded by tau, hold
// it. A property of the mesh. Collective.
std::vector<bool> OnCrack(WalkMesh &walk, const std::vector<Point3> &points,
                          const std::set<int> &attributes, double tau)
{
  auto &mesh = walk.mesh;
  MPI_Comm comm = mesh.GetComm();
  const int size = Mpi::Size(comm);
  std::set<int> cracked;
  std::vector<Point3> corners;
  mfem::Array<int> v;
  for (int be = 0; be < mesh.GetNBE(); be++)
  {
    if (attributes.contains(mesh.GetBdrAttribute(be)))
    {
      cracked.insert(mesh.GetBdrElementFaceIndex(be));
      mesh.GetBdrElementVertices(be, v);
      for (const int i : v)
      {
        corners.push_back(WalkVertex(mesh, i));
      }
    }
  }
  Point3 low, high;
  BoxOf(corners, low, high);
  std::array<double, 6> box = {low[0] - tau,  low[1] - tau,  low[2] - tau,
                               high[0] + tau, high[1] + tau, high[2] + tau};
  std::vector<double> boxes(6 * static_cast<std::size_t>(size));
  Mpi::Allgather(6, box.data(), boxes.data(), comm);
  std::vector<std::vector<double>> to(size);
  std::vector<std::vector<std::size_t>> asked(size);
  for (std::size_t i = 0; i < points.size(); i++)
  {
    for (int r = 0; r < size; r++)
    {
      const double *b = boxes.data() + 6 * r;
      const auto &x = points[i];
      if (b[0] <= x[0] && x[0] <= b[3] && b[1] <= x[1] && x[1] <= b[4] && b[2] <= x[2] &&
          x[2] <= b[5])
      {
        to[r].insert(to[r].end(), x.begin(), x.end());
        asked[r].push_back(i);
      }
    }
  }
  const auto from = Exchange(std::move(to), comm);
  std::vector<std::vector<double>> answer(size);
  std::optional<ElementPointLocator> cells;
  mfem::Array<int> faces, orientations;
  std::vector<int> candidates;
  for (int r = 0; r < size; r++)
  {
    for (std::size_t at = 0; at < from[r].size(); at += 3)
    {
      const Point3 x = {from[r][at], from[r][at + 1], from[r][at + 2]};
      bool near = false;
      if (!cells)
      {
        cells.emplace(mesh, 3);
      }
      int found = -1;
      mfem::IntegrationPoint ip;
      cells->Find(x, tau, found, ip, candidates);  // the candidates alone are read
      for (const int c : candidates)
      {
        mesh.GetElementFaces(c, faces, orientations);
        for (int k = 0; k < faces.Size() && !near; k++)
        {
          near = cracked.contains(faces[k]) &&
                 Distance(x, walk.CanonicalVertices(c, k)) <= tau;
        }
      }
      answer[r].push_back(near ? 1.0 : 0.0);
    }
  }
  const auto back = Exchange(std::move(answer), comm);
  std::vector<bool> on(points.size(), false);
  for (int r = 0; r < size; r++)
  {
    for (std::size_t k = 0; k < back[r].size(); k++)
    {
      on[asked[r][k]] = on[asked[r][k]] || back[r][k] != 0.0;
    }
  }
  return on;
}

// A walked triangle's record between ranks: the owner rank, the triangle's index there, its
// orientation, the mask of the rule points it walks for, its mirror planes (a bit per plane
// index; 0: none), the start cell (a local cell of the receiver, or -1 and the position of
// a ghost cell in the sender's face-neighbour list) and its three placed vertices.
constexpr int kItemValues = 16;
// The nearest boundary face of a point held by none (design note 19.8 (6)): the distance,
// the face's canonical vertices, the cell's key (compared lexicographically), then the
// answering rank and cell.
constexpr int kNearestCompared = 13, kNearestValues = 15;

// A walked triangle's record on a rank (kept until the walk returns; the review's MAJOR-1:
// its geometry is made where it is read): its owner, index there, orientation, the mask of
// the rule points it is walked for, its mirror planes, its placed vertices, this rank's
// held and doubled points and their cells, the cells tested and the ghosts sent to (sorted;
// released once the phase's results are taken).
struct WalkItem
{
  int owner = 0, orientation = 1, mask = 0, mirror = 0;
  std::int64_t triangle = 0;
  std::array<Point3, 3> vertex;          // as placed
  int held = 0, doubled = 0;             // this rank's
  std::array<int, kRulePoints> element;  // the holding cell, -1
  std::vector<int> visited, forwarded;
};

// An item's geometry where it is read (a flood; the points' evaluation): the contraction-
// off unit's arithmetic (the same bits on every rank, every time), then mirrored through
// its planes in ascending index (design note 19.9: the decision point and the frame too).
struct ItemGeometry
{
  std::array<Point3, 3> walked;         // as walked (mirrored)
  std::array<Point3, kRulePoints> x;    // the points evaluated (mirrored)
  std::array<Lattice3, kRulePoints> y;  // the decision points on the lattice
  std::array<Lattice3, 3> frame;        // n, e1, e2 quantised (mirrored)
  double area = 0.0;
};

// The item of a record (its cells unset).
WalkItem MakeItem(const double *record)
{
  WalkItem item;
  item.owner = static_cast<int>(record[0]);
  item.triangle = static_cast<std::int64_t>(record[1]);
  item.orientation = static_cast<int>(record[2]);
  item.mask = static_cast<int>(record[3]);
  item.mirror = static_cast<int>(record[4]);
  for (int k = 0; k < 3; k++)
  {
    item.vertex[k] = {record[7 + 3 * k], record[8 + 3 * k], record[9 + 3 * k]};
  }
  item.element.fill(-1);
  return item;
}

ItemGeometry GeometryOf(const WalkItem &item, const Lattice &lattice, double tau,
                        const std::vector<MirrorPlane> *planes)
{
  PlacedTriangle t;
  t.orientation = item.orientation;
  t.vertex = item.vertex;
  ItemGeometry g;
  g.walked = t.vertex;
  const auto frame = FrameOf(t);
  g.area = frame.area;
  g.x = RulePointsOf(t);
  std::array<Point3, kRulePoints> y;
  for (int q = 0; q < kRulePoints; q++)
  {
    y[q] = DecisionPoint(g.x[q], frame.normal, tau);
  }
  std::array<Point3, 3> directions = {frame.normal, frame.e1, frame.e2};
  for (int i = 0; item.mirror && planes && i < static_cast<int>(planes->size()); i++)
  {
    if (item.mirror & (1 << i))
    {
      const auto &plane = (*planes)[i];
      for (auto &p : g.walked)
        p = plane.Reflect(p);
      for (auto &p : g.x)
        p = plane.Reflect(p);
      for (auto &p : y)
        p = plane.Reflect(p);
      for (auto &d : directions)
        d = plane.ReflectDirection(d);
    }
  }
  for (int q = 0; q < kRulePoints; q++)
  {
    g.y[q] = lattice.Quantise(y[q]);
  }
  for (int k = 0; k < 3; k++)
  {
    g.frame[k] = QuantiseDirection(directions[k]);
  }
  return g;
}

// THE WALK ON A RANK (design note 19.4 (2), (3), 19.8 (4)): the items it has met (each
// made once, keyed by owner, triangle and mirror planes), the (item, cell) pairs visited
// (each cell tested once an item) and the (item, ghost cell) pairs forwarded.
class Walker
{
public:
  Walker(WalkMesh &walk_, const WalkSettings &settings_) : walk(walk_), settings(settings_)
  {
  }
  WalkMesh &walk;
  const WalkSettings &settings;
  std::vector<WalkItem> items;
  struct KeyHash
  {
    std::size_t operator()(const std::array<std::int64_t, 3> &k) const
    {
      return std::hash<std::uint64_t>()((std::uint64_t(k[1]) * 0x9E3779B97F4A7C15ull) ^
                                        (std::uint64_t(k[0]) << 8) ^ std::uint64_t(k[2]));
    }
  };
  std::unordered_map<std::array<std::int64_t, 3>, int, KeyHash> slot_of;
  // The nearest boundary face of a point beyond one (design note 19.8 (6)), only for such a
  // point: per (slot << 3 | q) the distance, the face's canonical vertices, the cell's key,
  // the answering rank and cell (kNearestValues, compared on the first kNearestCompared).
  std::unordered_map<std::uint64_t, std::array<double, kNearestValues>> nearest;

  int Slot(const double *record)
  {
    const std::array<std::int64_t, 3> key = {static_cast<std::int64_t>(record[0]),
                                             static_cast<std::int64_t>(record[1]),
                                             static_cast<std::int64_t>(record[4])};
    const auto [it, made] = slot_of.try_emplace(key, static_cast<int>(items.size()));
    if (made)
    {
      items.push_back(MakeItem(record));
    }
    items[it->second].mask |= static_cast<int>(record[3]);
    return it->second;
  }
  void Flood(int slot, int start, std::vector<std::vector<double>> &to);
  void Rounds(std::vector<std::vector<double>> to);
  // The visit records freed once a phase's results are taken (the review's MAJOR-1).
  void Release();
  // Every item freed once the held points are made.
  void Free();

private:
  void Test(WalkItem &item, const ItemGeometry &g, int slot, int c);
};

// The exact test of an item's points in local cell c (design note 19.8 (2)-(6)): a point
// held, held again (doubled), or beyond a boundary face of c: its distance to that face's
// triangle and the face's key, the nearest kept (a mirror item's points are not extended).
void Walker::Test(WalkItem &item, const ItemGeometry &g, int slot, int c)
{
  const auto &cell = walk.Cell(c);
  for (int q = 0; q < kRulePoints; q++)
  {
    const int bit = 1 << q;
    const int beyond = (item.mask & bit) ? FacesBeyond(cell, g.y[q], g.frame) : -1;
    if (beyond == 0)
    {
      item.doubled |= (item.held & bit);
      item.element[q] = (item.held & bit) ? item.element[q] : c;
      item.held |= bit;
    }
    for (int k = 0; beyond > 0 && !item.mirror && k < 4; k++)
    {
      if (!(beyond & walk.boundary[c] & (1 << k)))
      {
        continue;
      }
      const auto face = walk.CanonicalVertices(c, k);
      const auto key = walk.CellKey(c);
      std::array<double, kNearestValues> answer = {Distance(g.x[q], face),
                                                   face[0][0],
                                                   face[0][1],
                                                   face[0][2],
                                                   face[1][0],
                                                   face[1][1],
                                                   face[1][2],
                                                   face[2][0],
                                                   face[2][1],
                                                   face[2][2],
                                                   double(key[0]),
                                                   double(key[1]),
                                                   double(key[2]),
                                                   double(Mpi::Rank(walk.mesh.GetComm())),
                                                   double(c)};
      const auto [it, made] =
          nearest.try_emplace((std::uint64_t(slot) << 3) | std::uint64_t(q), answer);
      if (!made && std::lexicographical_compare(
                       answer.begin(), answer.begin() + kNearestCompared,
                       it->second.begin(), it->second.begin() + kNearestCompared))
      {
        it->second = answer;
      }
    }
  }
}

// The local flood of an item from cell `start` through the face neighbours whose box,
// expanded by delta_out, meets the walked triangle; a ghost neighbour's rank receives the
// item (once a ghost cell) in the next round.
void Walker::Flood(int slot, int start, std::vector<std::vector<double>> &to)
{
  auto &item = items[slot];
  const auto g = GeometryOf(item, walk.lattice, settings.tau, settings.planes);
  std::vector<int> stack = {start};
  std::unordered_set<int> now;  // this flood's tested cells; the earlier ones in visited
  while (!stack.empty())
  {
    const int c = stack.back();
    stack.pop_back();
    if (std::binary_search(item.visited.begin(), item.visited.end(), c) ||
        !now.insert(c).second)
    {
      continue;
    }
    Test(item, g, slot, c);
    for (int i = walk.offsets[c]; i < walk.offsets[c + 1]; i++)
    {
      const auto &n = walk.neighbours[i];
      if (!TriangleMeetsBox(g.walked, n.ghost ? walk.ghost_low[n.index] : walk.low[n.index],
                            n.ghost ? walk.ghost_high[n.index] : walk.high[n.index],
                            settings.delta_out))
      {
        continue;
      }
      if (!n.ghost)
      {
        stack.push_back(n.index);
      }
      else if (const auto at =
                   std::lower_bound(item.forwarded.begin(), item.forwarded.end(), n.index);
               at == item.forwarded.end() || *at != n.index)
      {
        item.forwarded.insert(at, n.index);
        auto &r = to[walk.ghost_rank[n.index]];
        r.insert(r.end(), {double(item.owner), double(item.triangle),
                           double(item.orientation), double(item.mask), double(item.mirror),
                           -1.0, double(walk.ghost_slot[n.index])});
        for (const auto &v : item.vertex)
        {
          r.insert(r.end(), v.begin(), v.end());
        }
      }
    }
  }
  const auto middle = item.visited.insert(item.visited.end(), now.begin(), now.end());
  std::sort(middle, item.visited.end());
  std::inplace_merge(item.visited.begin(), middle, item.visited.end());
}

void Walker::Release()
{
  for (auto &item : items)
  {
    std::vector<int>().swap(item.visited);
    std::vector<int>().swap(item.forwarded);
  }
  decltype(nearest)().swap(nearest);
}

void Walker::Free()
{
  Release();
  decltype(items)().swap(items);
  decltype(slot_of)().swap(slot_of);
}

// The exchange rounds (design note 19.4 (2)): until no rank forwards an item.
void Walker::Rounds(std::vector<std::vector<double>> to)
{
  MPI_Comm comm = walk.mesh.GetComm();
  while (true)
  {
    double count = 0.0;
    for (const auto &r : to)
    {
      count += static_cast<double>(r.size());
    }
    Mpi::GlobalSum(1, &count, comm);
    if (count == 0.0)
    {
      return;
    }
    ServingPartAdd("the walk's exchange rounds (count)", 1.0);  // log only
    const auto from = Exchange(std::move(to), comm);
    to.assign(from.size(), {});
    for (std::size_t r = 0; r < from.size(); r++)
    {
      for (std::size_t at = 0; at + kItemValues <= from[r].size(); at += kItemValues)
      {
        const double *record = from[r].data() + at;
        const int start =
            (record[5] >= 0.0)
                ? static_cast<int>(record[5])
                : walk.LocalCellOf(static_cast<int>(r), static_cast<int>(record[6]));
        Flood(Slot(record), start, to);
      }
    }
  }
}

// The start of items with no vertex start (design note 19.8 (7): a triangle lying in a
// crack; 19.9: a mirror image): each record's point (x y z in `points`) located by the
// locator, the record sent to the holding rank with its cell; a point in no cell starts
// nothing. Collective.
void LocateStarts(mfem::ParMesh &mesh, const std::vector<double> &points,
                  std::vector<double> records, std::vector<std::vector<double>> &to)
{
  double count = static_cast<double>(points.size());
  Mpi::GlobalSum(1, &count, mesh.GetComm());
  if (count == 0.0)
  {
    return;
  }
  const std::size_t n = points.size() / 3;
  mfem::Vector xyz(static_cast<int>(3 * n));
  for (std::size_t i = 0; i < n; i++)
  {
    for (int d = 0; d < 3; d++)
    {
      xyz(static_cast<int>(d * n + i)) = points[3 * i + d];
    }
  }
  // the candidates by cell, the cell's length taken from the mesh
  DistributedPointLocator locator(mesh, 3, 0, kLocatorReceiveBarBytes, 0.0);
  const auto found = locator.Locate(xyz, nullptr, false);
  {
    const auto &st = locator.Stats();  // log only
    ServingLocatorParts(st.scan, st.calls, st.answers, static_cast<double>(st.rounds),
                        static_cast<double>(st.sent), static_cast<double>(st.received));
    ServingPartAdd("the point locator's points (count)", static_cast<double>(st.points));
    ServingPartAdd("the point locator's first points of a cell (count)",
                   static_cast<double>(st.firsts));
    ServingPartAdd("the point locator's cells learned (count)",
                   static_cast<double>(st.cells));
    // each locator's largest, added over the stage's locators (the parts add): with
    // the locators' count the reader has the mean of the largest
    ServingPartAdd("the point locator's largest receive of a round, added over the "
                   "locators (count)",
                   static_cast<double>(st.most_received));
    ServingPartAdd("the point locator's largest message to one rank, added over the "
                   "locators (count)",
                   static_cast<double>(st.largest_message));
    ServingPartAdd("the point locator's locators (count)", 1.0);
    ServingPartAdd("the point locator's counts' call", st.calls_counts);
    ServingPartAdd("the point locator's coordinates' call", st.calls_coordinates);
    ServingPartAdd("the point locator's answers' call", st.calls_answers);
    ServingPartAdd("the point locator's declined attempts (count)",
                   static_cast<double>(st.declined));
    ServingPartAdd("the point locator's ranks sent to, added over the rounds (count)",
                   static_cast<double>(st.destinations));
  }
  for (std::size_t i = 0; i < n; i++)
  {
    if (found.owners[i] < Mpi::Size(mesh.GetComm()))
    {
      records[kItemValues * i + 5] = found.elements[i];
      auto &r = to[found.owners[i]];
      r.insert(r.end(), records.begin() + kItemValues * i,
               records.begin() + kItemValues * (i + 1));
    }
  }
}

// The items' results to their owners (design note 19.8 (5), (6)): the triangle, its mirror
// planes, the points this rank holds and holds twice, the count of points it holds none of
// with a nearest boundary face and those (q, then the face's values) and, with
// record_holders, each point's holding cell's key ({-1, -1, -1} none).
std::vector<std::vector<double>> Results(Walker &walker, bool holders, int size,
                                         std::size_t begin)
{
  std::vector<std::vector<double>> to(size);
  for (std::size_t i = begin; i < walker.items.size(); i++)
  {
    const auto &item = walker.items[i];
    auto &r = to[item.owner];
    r.insert(r.end(), {double(item.triangle), double(item.mirror), double(item.held),
                       double(item.doubled)});
    std::vector<double> nearest;
    for (int q = 0; q < kRulePoints; q++)
    {
      const auto found = walker.nearest.find((std::uint64_t(i) << 3) | std::uint64_t(q));
      if ((item.mask & ~item.held & (1 << q)) && found != walker.nearest.end())
      {
        nearest.push_back(q);
        nearest.insert(nearest.end(), found->second.begin(), found->second.end());
      }
    }
    r.push_back(static_cast<double>(nearest.size() / (1 + kNearestValues)));
    r.insert(r.end(), nearest.begin(), nearest.end());
    for (int q = 0; holders && q < kRulePoints; q++)
    {
      const auto key = (item.element[q] >= 0) ? walker.walk.CellKey(item.element[q])
                                              : Lattice3{-1, -1, -1};
      r.insert(r.end(), {double(key[0]), double(key[1]), double(key[2])});
    }
  }
  return to;
}

// THE OWNER'S COUNT (design note 19.8 (5)): a triangle's points held by the ranks' cells
// (mirrored for a mirror item), doubled where two cells hold one; with record_holders the
// holders. Returns, per triangle with any, the nearest boundary face of each point held by
// none over the ranks (19.8 (6): the smallest, ties by the key).
using Nearest = std::array<std::array<double, kNearestValues>, kRulePoints>;
std::map<std::int64_t, Nearest> MergeResults(const std::vector<std::vector<double>> &from,
                                             WalkedWalls &walked, bool holders)
{
  std::map<std::int64_t, Nearest> nearest;
  for (const auto &r : from)
  {
    for (std::size_t at = 0; at < r.size();)
    {
      const auto t = static_cast<std::int64_t>(r[at]);
      const int mirror = static_cast<int>(r[at + 1]), held = static_cast<int>(r[at + 2]);
      auto &triangle = walked.triangles[t];
      auto &into = mirror ? triangle.mirrored : triangle.held;
      triangle.doubled |= static_cast<int>(r[at + 3]) | (into & held);
      into |= held;
      const int n = static_cast<int>(r[at + 4]);
      at += 5;
      for (int i = 0; i < n; i++, at += 1 + kNearestValues)
      {
        const auto [it, made] = nearest.try_emplace(t);
        if (made)
        {
          for (auto &face : it->second)
          {
            face.fill(std::numeric_limits<double>::infinity());
          }
        }
        auto &best = it->second[static_cast<int>(r[at])];
        if (std::lexicographical_compare(r.begin() + at + 1,
                                         r.begin() + at + 1 + kNearestCompared,
                                         best.begin(), best.begin() + kNearestCompared))
        {
          std::copy_n(r.begin() + at + 1, kNearestValues, best.begin());
        }
      }
      for (int q = 0; holders && q < kRulePoints; q++, at += 3)
      {
        if (held & (1 << q))
        {
          walked.holders[kRulePoints * t + q] = {static_cast<std::int64_t>(r[at]),
                                                 static_cast<std::int64_t>(r[at + 1]),
                                                 static_cast<std::int64_t>(r[at + 2])};
        }
      }
    }
  }
  return nearest;
}
// The record of a placed triangle (kItemValues), its start cell unset.
// The orientation of a placed placement's triangles: the sign of its placing map's
// determinant, the composed frame's (page H2: M_p = M_r^T M_m in plan, s_z in z) by which
// LocatePlacedWalls places them (the placed normal is det(map) times the placed vertices').
int PlacedOrientation(const Placement &p, const HeldEntries &held)
{
  const auto f = ComposePlacedFrame(p, p.reading, held.builds.at(p.build));
  MFEM_VERIFY(f, "A located placement composes no frame!");
  const auto &M = f->frame;
  return ((M[0] * M[3] - M[1] * M[2] < 0.0) ? -1 : 1) * f->s_z;
}

std::array<double, kItemValues> TriangleRecord(int owner, std::size_t index,
                                               int orientation, int mask, int mirror,
                                               const std::array<Point3, 3> &vertex)
{
  std::array<double, kItemValues> record = {
      double(owner), double(index), double(orientation), double(mask), double(mirror),
      -1.0,          -1.0};
  for (int k = 0; k < 3; k++)
  {
    std::copy(vertex[k].begin(), vertex[k].end(), record.begin() + 7 + 3 * k);
  }
  return record;
}

}  // namespace

WalkedWalls WalkPlacedWalls(mfem::ParMesh &mesh, const std::vector<Placement> &block,
                            const HeldEntries &held, const LocatedWalls &walls,
                            const WalkSettings &settings)
{
  MPI_Comm comm = mesh.GetComm();
  const int size = Mpi::Size(comm), me = Mpi::Rank(comm);
  // Its parts by rank (log only): the mesh tables; the centroid starts; its rounds.
  const auto since = [](std::chrono::steady_clock::time_point t)
  { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count(); };
  auto part_started = std::chrono::steady_clock::now();
  WalkMesh walk(mesh);
  ServingPartAdd("of the walk: the mesh tables", since(part_started));
  Walker walker(walk, settings);
  WalkedWalls walked;
  std::vector<Point3> points(walls.rank.size());
  for (std::size_t v = 0; v < points.size(); v++)
  {
    std::copy_n(walls.points.begin() + 3 * v, 3, points[v].begin());
  }
  const auto on_crack =
      settings.crack_attributes.empty()
          ? std::vector<bool>(points.size(), false)
          : OnCrack(walk, points, settings.crack_attributes, settings.tau);
  // Each triangle to the cells of its vertices off a crack; with none, its centroid's
  // decision point is located (design note 19.8 (7)).
  std::vector<std::vector<double>> to(size);
  std::vector<double> centroids, centroid_records;
  walked.offsets.push_back(0);
  for (std::size_t p = 0; p < block.size(); p++)
  {
    const int orientation = walls.unplaced[p] ? 1 : PlacedOrientation(block[p], held);
    const auto *T =
        walls.unplaced[p] ? nullptr : &held.builds.at(block[p].build).stored.cells;
    for (std::size_t t = 0; T && t < T->size() / 3; t++)
    {
      PlacedTriangle triangle;
      triangle.orientation = orientation;
      std::set<std::pair<int, int>> starts;
      for (int k = 0; k < 3; k++)
      {
        const std::size_t v = walls.offsets[p] + (*T)[3 * t + k];
        triangle.vertex[k] = points[v];
        if (walls.rank[v] >= 0 && !on_crack[v])
        {
          starts.insert({walls.rank[v], walls.element[v]});
        }
      }
      const auto frame = FrameOf(triangle);
      walked.triangles.push_back({0, 0, 0, 0, frame.area});
      auto record = TriangleRecord(me, walked.triangles.size() - 1, orientation, 0x7F, 0,
                                   triangle.vertex);
      if (!(frame.area > 0.0))
      {
        continue;  // no weight: not walked, not counted
      }
      for (const auto &[rank, element] : starts)
      {
        record[5] = element;
        to[rank].insert(to[rank].end(), record.begin(), record.end());
      }
      if (starts.empty())
      {
        const auto y = DecisionPoint(RulePointsOf(triangle)[0], frame.normal, settings.tau);
        centroids.insert(centroids.end(), y.begin(), y.end());
        centroid_records.insert(centroid_records.end(), record.begin(), record.end());
      }
    }
    walked.offsets.push_back(walked.triangles.size());
  }
  // The record of the block's triangle t, made again where a point held by none needs it.
  const auto RecordOf = [&](std::size_t t)
  {
    const std::size_t p =
        std::upper_bound(walked.offsets.begin(), walked.offsets.end(), t) -
        walked.offsets.begin() - 1;
    const auto &T = held.builds.at(block[p].build).stored.cells;
    std::array<Point3, 3> vertex;
    for (int k = 0; k < 3; k++)
    {
      vertex[k] = points[walls.offsets[p] + T[3 * (t - walked.offsets[p]) + k]];
    }
    return TriangleRecord(me, t, PlacedOrientation(block[p], held), 0x7F, 0, vertex);
  };
  walked.centroid_starts = centroids.size() / 3;
  part_started = std::chrono::steady_clock::now();
  LocateStarts(mesh, centroids, centroid_records, to);
  ServingPartAdd("of the walk: the centroid starts located", since(part_started));
  ServingPartAdd("the walk's centroid starts (count)",
                 static_cast<double>(walked.centroid_starts));
  part_started = std::chrono::steady_clock::now();
  walker.Rounds(std::move(to));
  ServingPartAdd("of the walk: its rounds over the ranks", since(part_started));
  if (settings.record_holders)
  {
    walked.holders.assign(kRulePoints * walked.triangles.size(), Lattice3{-1, -1, -1});
  }
  const auto nearest =
      MergeResults(Exchange(Results(walker, settings.record_holders, size, 0), comm),
                   walked, settings.record_holders);
  // The triangles that visited this rank's cells, for the Maxwell line pieces (WM-R2 QM3):
  // every item is made once a triangle, its visited cells sorted and unique.
  for (const auto &item : walker.items)
  {
    if (settings.record_visits && !item.mirror && !item.visited.empty())
    {
      walked.visits.push_back(
          {item.owner, item.orientation, item.triangle, item.vertex, item.visited});
    }
  }
  std::sort(walked.visits.begin(), walked.visits.end(),
            [](const WalkVisit &a, const WalkVisit &b)
            { return std::tie(a.owner, a.triangle) < std::tie(b.owner, b.triangle); });
  walker.Release();
  // A point held by none (design note 19.8 (6), 19.9): within delta_out of the nearest
  // boundary face, that cell's rank evaluates it extended; else beyond a Natural truncation
  // plane its mirror image is walked (the points of a triangle grouped by their planes);
  // else DRIVE.
  std::vector<std::vector<double>> extend(size);
  std::vector<double> mirror_points, mirror_records;
  for (std::size_t t = 0; t < walked.triangles.size(); t++)
  {
    auto &triangle = walked.triangles[t];
    const int none = 0x7F & ~(triangle.held | triangle.doubled);
    const auto found = nearest.find(static_cast<std::int64_t>(t));
    std::map<int, int> planes_of;
    for (int q = 0; triangle.area > 0.0 && q < kRulePoints; q++)
    {
      if (!(none & (1 << q)))
      {
        continue;
      }
      if (found != nearest.end() && found->second[q][0] <= settings.delta_out)
      {
        triangle.extended |= 1 << q;
        auto &r = extend[static_cast<int>(found->second[q][13])];
        r.insert(r.end(), {double(t), double(q), found->second[q][14]});
        if (settings.record_holders)  // the extending cell's key
        {
          walked.holders[kRulePoints * t + q] = {std::int64_t(found->second[q][10]),
                                                 std::int64_t(found->second[q][11]),
                                                 std::int64_t(found->second[q][12])};
        }
        continue;
      }
      const auto x =
          GeometryOf(MakeItem(RecordOf(t).data()), walk.lattice, settings.tau, nullptr)
              .x[q];
      const auto image = settings.planes
                             ? ReflectIntoDomain(x, *settings.planes, settings.mirror_band,
                                                 settings.mirror_tolerance)
                             : std::nullopt;
      int bits = 0;
      for (const int i : image ? image->planes : std::vector<int>{})
      {
        bits |= 1 << i;
      }
      if (bits)
      {
        planes_of[bits] |= 1 << q;
      }
    }
    for (const auto &[bits, mask] : planes_of)
    {
      auto record = RecordOf(t);
      record[3] = mask;
      record[4] = bits;
      const auto image =
          GeometryOf(MakeItem(record.data()), walk.lattice, settings.tau, settings.planes);
      const auto &x = image.x[std::countr_zero(static_cast<unsigned>(mask))];
      mirror_points.insert(mirror_points.end(), x.begin(), x.end());
      mirror_records.insert(mirror_records.end(), record.begin(), record.end());
    }
  }
  // The mirror images walked as items of their own (design note 19.9), then counted.
  const std::size_t walked_items = walker.items.size();
  std::vector<std::vector<double>> mirror_to(size);
  LocateStarts(mesh, mirror_points, mirror_records, mirror_to);
  walker.Rounds(std::move(mirror_to));
  MergeResults(Exchange(Results(walker, settings.record_holders, size, walked_items), comm),
               walked, settings.record_holders);
  walker.Release();
  // The held points of this rank's cells, the extended ones with them (19.8 (6)); their
  // count first (the vector holds them exactly: the review's MAJOR-1).
  const auto asked = Exchange(std::move(extend), comm);
  std::size_t count = 0;
  for (const auto &item : walker.items)
  {
    count += std::popcount(static_cast<unsigned>(item.held));
  }
  for (const auto &r : asked)
  {
    count += r.size() / 3;
  }
  walked.held_points.reserve(count);
  for (const auto &item : walker.items)
  {
    if (!item.held)
    {
      continue;
    }
    const auto g = GeometryOf(item, walk.lattice, settings.tau, settings.planes);
    for (int q = 0; q < kRulePoints; q++)
    {
      if (item.held & (1 << q))
      {
        const auto ip = ExtendedReference(mesh, item.element[q], g.x[q]);
        walked.held_points.push_back(
            {item.owner, item.triangle, q, item.element[q], {ip.x, ip.y, ip.z}, g.area});
      }
    }
  }
  for (int r = 0; r < size; r++)
  {
    for (std::size_t at = 0; at + 3 <= asked[r].size(); at += 3)
    {
      const auto &item = walker.items.at(walker.slot_of.at(
          {std::int64_t(r), static_cast<std::int64_t>(asked[r][at]), std::int64_t(0)}));
      const int q = static_cast<int>(asked[r][at + 1]),
                e = static_cast<int>(asked[r][at + 2]);
      const auto g = GeometryOf(item, walk.lattice, settings.tau, nullptr);
      const auto ip = ExtendedReference(mesh, e, g.x[q]);
      walked.held_points.push_back({r, item.triangle, q, e, {ip.x, ip.y, ip.z}, g.area});
    }
  }
  walker.Free();
  std::sort(
      walked.held_points.begin(), walked.held_points.end(),
      [](const HeldPoint &a, const HeldPoint &b)
      { return std::tie(a.owner, a.triangle, a.q) < std::tie(b.owner, b.triangle, b.q); });
  // DRIVE (design note 19.8 (5), 19.9): per placement its points held by none (neither
  // extended nor mirrored) and those held twice.
  for (std::size_t p = 0; p < block.size(); p++)
  {
    std::size_t drive = 0;
    for (std::size_t t = walked.offsets[p]; t < walked.offsets[p + 1]; t++)
    {
      const auto &triangle = walked.triangles[t];
      const int counted = triangle.held | triangle.extended | triangle.mirrored;
      drive += (triangle.area > 0.0)
                   ? std::popcount(static_cast<unsigned>(0x7F & ~counted)) +
                         std::popcount(static_cast<unsigned>(triangle.doubled))
                   : 0;
    }
    walked.drive.push_back(drive);
  }
  return walked;
}

std::vector<std::vector<std::vector<double>>>
ProjectPlacedWalls(const WalkedWalls &walked, const std::vector<Placement> &block,
                   const HeldEntries &held,
                   std::span<const mfem::ParGridFunction *const> fields, MPI_Comm comm)
{
  const std::size_t F = fields.size(), n = walked.held_points.size();
  // The cell rank's partials (design note 19.5, 19.7; lane note N11): per (triangle,
  // owner) its held points sorted by q. All seven held once: {triangle, mask, 7, 3 loads a
  // field summed in rule order}; else {triangle, mask, count, per point q and its F
  // values}, which the owner adds in rule order: b is the same arithmetic at every rank
  // count and partition.
  constexpr int kAllPoints = (1 << kRulePoints) - 1;
  std::vector<std::vector<double>> to(Mpi::Size(comm));
  mfem::IntegrationPoint ip;
  for (std::size_t i = 0; i < n;)
  {
    const auto &first = walked.held_points[i];
    std::vector<double> loads(3 * F, 0.0), points;
    int mask = 0, count = 0;
    for (; i < n && walked.held_points[i].owner == first.owner &&
           walked.held_points[i].triangle == first.triangle;
         i++, count++)
    {
      const auto &point = walked.held_points[i];
      ip.Set3(point.reference[0], point.reference[1], point.reference[2]);
      points.push_back(double(point.q));
      for (std::size_t f = 0; f < F; f++)
      {
        const double value = fields[f]->GetValue(point.element, ip);
        AddPointLoad(point.q, point.area, value,
                     std::span<double, 3>(loads.data() + 3 * f, 3));
        points.push_back(value);
      }
      mask |= 1 << point.q;
    }
    auto &r = to[first.owner];
    r.insert(r.end(), {double(first.triangle), double(mask), double(count)});
    const auto &part = (mask == kAllPoints && count == kRulePoints) ? loads : points;
    r.insert(r.end(), part.begin(), part.end());
  }
  // The owner (design note 19.5, 19.7): a triangle's terms (a whole partial at q = 0, else
  // each point at its q) in the order of (q, its partial's lowest held point), a point's
  // load added as the cell rank adds it; then b over each wall in triangle order.
  const auto from = Exchange(std::move(to), comm);
  struct Term
  {
    std::int64_t triangle;
    int q, lowest;
    bool whole;
    const double *data;
  };
  std::vector<Term> terms;
  for (const auto &r : from)
  {
    for (std::size_t at = 0; at + 3 <= r.size();)
    {
      const auto t = static_cast<std::int64_t>(r[at]);
      const int mask = static_cast<int>(r[at + 1]), count = static_cast<int>(r[at + 2]);
      const int lowest = std::countr_zero(static_cast<unsigned>(mask));
      const bool whole = (mask == kAllPoints && count == kRulePoints);
      for (int j = 0, end = whole ? 1 : count; j < end; j++)
      {
        const std::size_t q_at = at + 3 + j * (1 + F);
        terms.push_back({t, whole ? 0 : static_cast<int>(r[q_at]), lowest, whole,
                         whole ? r.data() + at + 3 : r.data() + q_at + 1});
      }
      at += 3 + (whole ? 3 * F : count * (1 + F));
    }
  }
  std::stable_sort(terms.begin(), terms.end(),
                   [](const Term &a, const Term &b)
                   {
                     return std::tie(a.triangle, a.q, a.lowest) <
                            std::tie(b.triangle, b.q, b.lowest);
                   });
  std::vector<double> loads(3 * F * walked.triangles.size(), 0.0);  // [t][f][k]
  for (const auto &term : terms)
  {
    double *load = loads.data() + 3 * F * term.triangle;
    for (std::size_t f = 0; f < F; f++)
    {
      if (!term.whole)
      {
        AddPointLoad(term.q, walked.triangles[term.triangle].area, term.data[f],
                     std::span<double, 3>(load + 3 * f, 3));
        continue;
      }
      for (int k = 0; k < 3; k++)
      {
        load[3 * f + k] += term.data[3 * f + k];
      }
    }
  }
  std::vector<std::vector<std::vector<double>>> b(block.size());
  for (std::size_t p = 0; p < block.size(); p++)
  {
    const auto &stored = held.builds.at(block[p].build).stored;
    const std::size_t begin = walked.offsets[p], nt = walked.offsets[p + 1] - begin;
    for (std::size_t f = 0; f < F; f++)
    {
      std::vector<double> per(3 * nt);
      for (std::size_t t = 0; t < nt; t++)
      {
        std::copy_n(loads.begin() + 3 * F * (begin + t) + 3 * f, 3, per.begin() + 3 * t);
      }
      b[p].push_back(nt ? AssembleWallLoad(stored.cells, per, stored.X.size() / 3)
                        : std::vector<double>{});
    }
  }
  return b;
}

}  // namespace palace::identv2
