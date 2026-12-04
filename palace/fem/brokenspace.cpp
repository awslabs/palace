// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "brokenspace.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <unordered_map>
#include <utility>
#include "utils/communication.hpp"

namespace palace
{

namespace
{

enum EntityType : int
{
  VERTEX = 0,
  EDGE = 1,
  FACE = 2
};

// Build a communicator over the shared entities of the given type, with nslots consecutive
// L-dofs per shared entity, and return the local index of each shared entity in the order
// of the communicator L-dofs. In 2D, faces are the mesh edges. Shared entities are listed
// in the same order by all processes of a group, which makes the slot layout consistent.
std::unique_ptr<mfem::GroupCommunicator> BuildSharedEntityComm(mfem::ParMesh &mesh,
                                                               EntityType type, int nslots,
                                                               std::vector<int> &entities)
{
  const int dim = mesh.Dimension();
  const bool edges = (type == EDGE || (type == FACE && dim == 2));
  auto Count = [&](int g)
  {
    if (type == VERTEX)
    {
      return mesh.GroupNVertices(g);
    }
    if (edges)
    {
      return mesh.GroupNEdges(g);
    }
    return mesh.GroupNTriangles(g) + mesh.GroupNQuadrilaterals(g);
  };
  auto Entity = [&](int g, int i)
  {
    if (type == VERTEX)
    {
      return mesh.GroupVertex(g, i);
    }
    if (edges)
    {
      return mesh.GroupEdge(g, i);
    }
    const int ntri = mesh.GroupNTriangles(g);
    return (i < ntri) ? mesh.GroupTriangle(g, i) : mesh.GroupQuadrilateral(g, i - ntri);
  };

  auto gc = std::make_unique<mfem::GroupCommunicator>(mesh.gtopo);
  mfem::Table &group_ldof = gc->GroupLDofTable();
  const int ngroups = mesh.GetNGroups();
  group_ldof.MakeI(ngroups);
  for (int g = 1; g < ngroups; g++)
  {
    group_ldof.AddColumnsInRow(g, Count(g) * nslots);
  }
  group_ldof.MakeJ();
  entities.clear();
  for (int g = 1; g < ngroups; g++)
  {
    for (int i = 0; i < Count(g); i++)
    {
      const int p = static_cast<int>(entities.size());
      entities.push_back(Entity(g, i));
      for (int s = 0; s < nslots; s++)
      {
        group_ldof.AddConnection(g, p * nslots + s);
      }
    }
  }
  group_ldof.ShiftUpI();
  gc->Finalize();
  return gc;
}

// Reduce values over all processes sharing each entity, and broadcast the result.
template <typename T>
void ReduceShared(const mfem::GroupCommunicator &gc, const std::vector<int> &entities,
                  int nslots, std::vector<T> &buf,
                  void (*Op)(mfem::GroupCommunicator::OpData<T>))
{
  MFEM_ASSERT(buf.size() == entities.size() * nslots,
              "Unexpected buffer size for shared entity reduction!");
  gc.Reduce<T>(buf.data(), Op);
  gc.Bcast<T>(buf.data());
}

// Reduce a per-entity value over the processes sharing each entity (one slot per entity).
template <typename T>
void ReduceSharedEntities(const mfem::GroupCommunicator &gc,
                          const std::vector<int> &entities, std::vector<T> &values,
                          void (*Op)(mfem::GroupCommunicator::OpData<T>))
{
  std::vector<T> buf(entities.size());
  for (std::size_t p = 0; p < entities.size(); p++)
  {
    buf[p] = values[entities[p]];
  }
  ReduceShared(gc, entities, 1, buf, Op);
  for (std::size_t p = 0; p < entities.size(); p++)
  {
    values[entities[p]] = buf[p];
  }
}

}  // namespace

bool CrackSides::Any() const
{
  return std::any_of(split.begin(), split.end(), [](auto bits) { return bits != 0; });
}

std::uint32_t CrackSides::CopyBits(int e) const
{
  std::uint32_t bits = 0;
  for (int b = 0; b < 32; b++)
  {
    if (((split[e] >> b) & 1u) && GetVersion(e, b) > 0)
    {
      bits |= (std::uint32_t(1) << b);
    }
  }
  return bits;
}

void CrackSides::Reset(std::size_t ne)
{
  split.assign(ne, 0);
  version.assign(ne, {0, 0, 0, 0});
  carrier.assign(ne, 0);
  side.assign(ne, 0);
}

namespace mesh
{

CrackSides ComputeCrackSides(const mfem::ParMesh &cmesh,
                             const mfem::Array<int> &bdr_attr_marker)
{
  // Many mfem::ParMesh accessors for shared entities are not const.
  auto &mesh = const_cast<mfem::ParMesh &>(cmesh);
  MPI_Comm comm = mesh.GetComm();
  const int dim = mesh.Dimension();
  MFEM_VERIFY(dim == 2 || dim == 3,
              "Interior boundary sides are only supported for 2D and 3D meshes!");
  const int ne = mesh.GetNE(), nf = mesh.GetNumFaces(), nv = mesh.GetNV();
  const int nedges = (dim == 3) ? mesh.GetNEdges() : nf;
  CrackSides sides;
  sides.Reset(ne);
  MFEM_VERIFY(!HasHangingEntities(mesh),
              "Interior boundary sides can only be discovered on a mesh without hanging "
              "entities!");

  // Faces shared with other processes (interior faces, the neighbor element is remote).
  std::vector<int> shared_faces;
  auto gc_face = BuildSharedEntityComm(mesh, FACE, 1, shared_faces);
  std::vector<char> is_shared_face(nf, 0);
  for (auto f : shared_faces)
  {
    is_shared_face[f] = 1;
  }

  // Interior faces carrying one of the marked boundary attributes. The boundary element of
  // a face on a process boundary may only exist on one side, so agree on shared faces.
  std::vector<int> sheet_face(nf, 0);
  for (int be = 0; be < mesh.GetNBE(); be++)
  {
    const int attr = mesh.GetBdrAttribute(be);
    if (attr > 0 && attr <= bdr_attr_marker.Size() && bdr_attr_marker[attr - 1])
    {
      sheet_face[mesh.GetBdrElementFaceIndex(be)] = 1;
    }
  }
  ReduceSharedEntities(*gc_face, shared_faces, sheet_face,
                       mfem::GroupCommunicator::Max<int>);
  int num_sheet_faces = 0;
  for (int f = 0; f < nf; f++)
  {
    if (sheet_face[f])
    {
      int e1, e2;
      mesh.GetFaceElements(f, &e1, &e2);
      if (!is_shared_face[f] && e2 < 0)
      {
        sheet_face[f] = 0;  // Exterior boundary, nothing to break
      }
      else
      {
        num_sheet_faces++;
      }
    }
  }
  Mpi::GlobalSum(1, &num_sheet_faces, comm);
  if (num_sheet_faces == 0)
  {
    return sides;
  }

  // Vertices and edges of interior boundary faces (in 2D, the edges are the faces). An
  // entity on a process boundary may belong to interior boundary faces of another process
  // only, so agree on shared entities.
  std::vector<int> sheet_vert(nv, 0), sheet_edge(nedges, 0);
  mfem::Array<int> fv, fe, fo;
  for (int f = 0; f < nf; f++)
  {
    if (!sheet_face[f])
    {
      continue;
    }
    mesh.GetFaceVertices(f, fv);
    for (auto v : fv)
    {
      sheet_vert[v] = 1;
    }
    if (dim == 3)
    {
      mesh.GetFaceEdges(f, fe, fo);
      for (auto edge : fe)
      {
        sheet_edge[edge] = 1;
      }
    }
    else
    {
      sheet_edge[f] = 1;
    }
  }
  std::vector<int> shared_verts, shared_edges;
  auto gc_vert = BuildSharedEntityComm(mesh, VERTEX, 1, shared_verts);
  ReduceSharedEntities(*gc_vert, shared_verts, sheet_vert,
                       mfem::GroupCommunicator::Max<int>);
  std::unique_ptr<mfem::GroupCommunicator> gc_edge;
  if (dim == 3)
  {
    gc_edge = BuildSharedEntityComm(mesh, EDGE, 1, shared_edges);
    ReduceSharedEntities(*gc_edge, shared_edges, sheet_edge,
                         mfem::GroupCommunicator::Max<int>);
  }
  const auto &gc_edge_ref = (dim == 3) ? *gc_edge : *gc_face;
  const auto &shared_edges_ref = (dim == 3) ? shared_edges : shared_faces;

  // Collect (element, local entity) pairs for all interior boundary entities. Each such
  // pair is a node of a union-find structure: nodes of the same entity are joined when
  // their elements share a face containing the entity which is not an interior boundary
  // face.
  std::vector<char> touched(ne, 0);
  {
    std::unique_ptr<mfem::Table> vert_to_elem(mesh.GetVertexToElementTable());
    for (int v = 0; v < nv; v++)
    {
      if (sheet_vert[v])
      {
        const int *elems = vert_to_elem->GetRow(v);
        for (int k = 0; k < vert_to_elem->RowSize(v); k++)
        {
          touched[elems[k]] = 1;
        }
      }
    }
  }
  std::vector<int> node_offsets(ne + 1, 0), node_elem, node_bit, node_type, node_ent;
  {
    mfem::Array<int> ev, ee, eo, ef, efo;
    auto AddNode = [&](int e, int bit, int type, int ent)
    {
      node_elem.push_back(e);
      node_bit.push_back(bit);
      node_type.push_back(type);
      node_ent.push_back(ent);
    };
    for (int e = 0; e < ne; e++)
    {
      node_offsets[e] = static_cast<int>(node_elem.size());
      if (!touched[e])
      {
        continue;
      }
      const auto geom = mesh.GetElementGeometry(e);
      const int nv_e = mfem::Geometry::NumVerts[geom];
      const int ne_e = mfem::Geometry::NumEdges[geom];
      mesh.GetElementVertices(e, ev);
      for (int i = 0; i < ev.Size(); i++)
      {
        if (sheet_vert[ev[i]])
        {
          AddNode(e, i, VERTEX, ev[i]);
        }
      }
      mesh.GetElementEdges(e, ee, eo);
      for (int i = 0; i < ee.Size(); i++)
      {
        if (sheet_edge[ee[i]])
        {
          AddNode(e, nv_e + i, EDGE, ee[i]);
        }
      }
      if (dim == 3)
      {
        mesh.GetElementFaces(e, ef, efo);
        for (int i = 0; i < ef.Size(); i++)
        {
          if (sheet_face[ef[i]])
          {
            AddNode(e, nv_e + ne_e + i, FACE, ef[i]);
          }
        }
      }
      MFEM_VERIFY(nv_e + ne_e + ((dim == 3) ? ef.Size() : 0) <= 32,
                  "Too many local entities for an interior boundary side bitmask!");
    }
    node_offsets[ne] = static_cast<int>(node_elem.size());
  }
  auto FindNode = [&](int e, int type, int ent)
  {
    for (int k = node_offsets[e]; k < node_offsets[e + 1]; k++)
    {
      if (node_type[k] == type && node_ent[k] == ent)
      {
        return k;
      }
    }
    MFEM_ABORT("Unable to locate interior boundary entity in element " << e << "!");
    return -1;
  };

  // Global element numbers (as mfem::ParMesh::GetGlobalElementNum, which is collective on
  // first use while not all processes have interior boundary entities).
  long long elem_offset = 0;
  {
    long long ne_local = ne;
    MPI_Exscan(&ne_local, &elem_offset, 1, MPI_LONG_LONG, MPI_SUM, comm);
    if (Mpi::Rank(comm) == 0)
    {
      elem_offset = 0;  // MPI_Exscan leaves the result on the first process undefined
    }
  }
  auto GlobalElement = [elem_offset](int e)
  { return static_cast<double>(elem_offset + e); };

  // Union-find where each component carries the smallest global element number of its
  // members as its label.
  const int nn = static_cast<int>(node_elem.size());
  std::vector<int> parent(nn);
  std::iota(parent.begin(), parent.end(), 0);
  std::vector<double> label(nn);
  for (int k = 0; k < nn; k++)
  {
    label[k] = GlobalElement(node_elem[k]);
  }
  auto Find = [&parent](int k)
  {
    while (parent[k] != k)
    {
      parent[k] = parent[parent[k]];
      k = parent[k];
    }
    return k;
  };
  auto Union = [&](int a, int b)
  {
    a = Find(a);
    b = Find(b);
    if (a != b)
    {
      parent[a] = b;
      label[b] = std::min(label[a], label[b]);
    }
  };
  for (int f = 0; f < nf; f++)
  {
    if (sheet_face[f] || is_shared_face[f])
    {
      continue;
    }
    int e1, e2;
    mesh.GetFaceElements(f, &e1, &e2);
    if (e1 < 0 || e2 < 0 || !touched[e1] || !touched[e2])
    {
      continue;
    }
    mesh.GetFaceVertices(f, fv);
    for (auto v : fv)
    {
      if (sheet_vert[v])
      {
        Union(FindNode(e1, VERTEX, v), FindNode(e2, VERTEX, v));
      }
    }
    if (dim == 3)
    {
      mesh.GetFaceEdges(f, fe, fo);
      for (auto edge : fe)
      {
        if (sheet_edge[edge])
        {
          Union(FindNode(e1, EDGE, edge), FindNode(e2, EDGE, edge));
        }
      }
    }
  }

  // Join components across process boundaries: exchange the labels of the entities of each
  // shared face which is not an interior boundary face, until no label changes. The entity
  // slots of a face are ordered by global vertex numbers, identically on both processes.
  if (Mpi::Size(comm) > 1)
  {
    // Globally unique vertex identifiers: (rank, local index) of the owning process, which
    // is the master of the group of a shared vertex.
    std::vector<double> vert_id(nv);
    for (int v = 0; v < nv; v++)
    {
      vert_id[v] = std::ldexp(static_cast<double>(Mpi::Rank(comm)), 32) + v;
    }
    {
      std::vector<double> buf(shared_verts.size());
      for (std::size_t p = 0; p < shared_verts.size(); p++)
      {
        buf[p] = vert_id[shared_verts[p]];
      }
      gc_vert->Bcast<double>(buf.data());
      for (std::size_t p = 0; p < shared_verts.size(); p++)
      {
        vert_id[shared_verts[p]] = buf[p];
      }
    }
    auto GlobalVertex = [&](int v) { return vert_id[v]; };
    constexpr int max_face_verts = 4;
    const int nslots = (dim == 3) ? 2 * max_face_verts : 2;
    std::vector<int> faces;
    auto gc_slots = BuildSharedEntityComm(mesh, FACE, nslots, faces);
    std::vector<int> slot_node(faces.size() * nslots, -1);
    mfem::Array<int> edge_verts;
    for (std::size_t p = 0; p < faces.size(); p++)
    {
      const int f = faces[p];
      if (sheet_face[f])
      {
        continue;
      }
      int e1, e2;
      mesh.GetFaceElements(f, &e1, &e2);
      if (e1 < 0 || !touched[e1])
      {
        continue;
      }
      mesh.GetFaceVertices(f, fv);
      std::vector<std::pair<double, int>> verts;
      for (auto v : fv)
      {
        verts.emplace_back(GlobalVertex(v), v);
      }
      std::sort(verts.begin(), verts.end());
      for (std::size_t s = 0; s < verts.size(); s++)
      {
        if (sheet_vert[verts[s].second])
        {
          slot_node[p * nslots + s] = FindNode(e1, VERTEX, verts[s].second);
        }
      }
      if (dim == 3)
      {
        mesh.GetFaceEdges(f, fe, fo);
        std::vector<std::pair<std::array<double, 2>, int>> edges;
        for (auto edge : fe)
        {
          mesh.GetEdgeVertices(edge, edge_verts);
          const auto g0 = GlobalVertex(edge_verts[0]), g1 = GlobalVertex(edge_verts[1]);
          edges.push_back({{std::min(g0, g1), std::max(g0, g1)}, edge});
        }
        std::sort(edges.begin(), edges.end());
        for (std::size_t s = 0; s < edges.size(); s++)
        {
          if (sheet_edge[edges[s].second])
          {
            slot_node[p * nslots + max_face_verts + s] =
                FindNode(e1, EDGE, edges[s].second);
          }
        }
      }
    }
    std::vector<double> buf(slot_node.size());
    while (true)
    {
      for (std::size_t k = 0; k < slot_node.size(); k++)
      {
        buf[k] = (slot_node[k] >= 0) ? label[Find(slot_node[k])] : mfem::infinity();
      }
      ReduceShared(*gc_slots, faces, nslots, buf, mfem::GroupCommunicator::Min<double>);
      int changed = 0;
      for (std::size_t k = 0; k < slot_node.size(); k++)
      {
        if (slot_node[k] >= 0)
        {
          const int r = Find(slot_node[k]);
          if (buf[k] < label[r])
          {
            label[r] = buf[k];
            changed = 1;
          }
        }
      }
      Mpi::GlobalMax(1, &changed, comm);
      if (!changed)
      {
        break;
      }
    }
  }

  // Per-entity reductions over the nodes of an entity on all processes. The value function
  // returns NaN for nodes to skip.
  struct EntityInfo
  {
    int nent;
    const mfem::GroupCommunicator *gc;
    const std::vector<int> *shared;
  };
  const std::array<EntityInfo, 3> entity_info = {
      EntityInfo{nv, gc_vert.get(), &shared_verts},
      EntityInfo{nedges, &gc_edge_ref, &shared_edges_ref},
      EntityInfo{(dim == 3) ? nf : 0, gc_face.get(), &shared_faces}};
  auto EntityReduce = [&](auto &&value, bool use_max)
  {
    std::array<std::vector<double>, 3> out;
    for (int type = VERTEX; type <= FACE; type++)
    {
      const auto &info = entity_info[type];
      out[type].assign(info.nent, use_max ? -mfem::infinity() : mfem::infinity());
    }
    for (int k = 0; k < nn; k++)
    {
      const double v = value(k);
      if (!std::isnan(v))
      {
        auto &x = out[node_type[k]][node_ent[k]];
        x = use_max ? std::max(x, v) : std::min(x, v);
      }
    }
    for (int type = VERTEX; type <= FACE; type++)
    {
      const auto &info = entity_info[type];
      if (type != FACE || dim == 3)
      {
        ReduceSharedEntities(*info.gc, *info.shared, out[type],
                             use_max ? mfem::GroupCommunicator::Max<double>
                                     : mfem::GroupCommunicator::Min<double>);
      }
    }
    return out;
  };

  // An entity is split when the elements around it form more than one group.
  std::vector<double> comp(nn);
  for (int k = 0; k < nn; k++)
  {
    comp[k] = label[Find(k)];
  }
  const auto comp_min = EntityReduce([&](int k) { return comp[k]; }, false);
  const auto comp_max = EntityReduce([&](int k) { return comp[k]; }, true);
  auto Split = [&](int type, int ent)
  { return comp_min[type][ent] != comp_max[type][ent]; };

  // Each group of a split entity reads its own version of the DOFs of the entity: the rank
  // of its label among those of all groups of the entity, such that the group with the
  // smallest label reads the original DOFs. The labels are ranked by repeated reductions
  // of the smallest label larger than the previous one.
  std::vector<int> version(nn, -1);
  {
    auto prev = comp_min;
    for (int k = 0; k < nn; k++)
    {
      if (comp[k] == comp_min[node_type[k]][node_ent[k]])
      {
        version[k] = 0;
      }
    }
    for (int v = 1;; v++)
    {
      int remaining =
          std::any_of(version.begin(), version.end(), [](int w) { return w < 0; });
      Mpi::GlobalMax(1, &remaining, comm);
      if (!remaining)
      {
        break;
      }
      MFEM_VERIFY(v <= CrackSides::max_version,
                  "Too many sides around an interior boundary entity!");
      auto next = EntityReduce(
          [&](int k)
          {
            const double p = prev[node_type[k]][node_ent[k]];
            return (comp[k] > p) ? comp[k] : std::nan("");
          },
          false);
      for (int k = 0; k < nn; k++)
      {
        if (version[k] < 0 && comp[k] == next[node_type[k]][node_ent[k]])
        {
          version[k] = v;
        }
      }
      prev = std::move(next);
    }
  }
  for (int k = 0; k < nn; k++)
  {
    if (Split(node_type[k], node_ent[k]))
    {
      sides.split[node_elem[k]] |= (std::uint32_t(1) << node_bit[k]);
      sides.SetVersion(node_elem[k], node_bit[k], version[k]);
      sides.SetCarrier(node_elem[k], node_bit[k], node_type[k]);
    }
  }
  for (int e = 0; e < ne; e++)
  {
    sides.side[e] = elem_offset + e;
  }
  return sides;
}

bool HasHangingEntities(const mfem::ParMesh &mesh)
{
  int hanging = 0;
  if (mesh.Nonconforming())
  {
    // The lists include the ghost layer, so it is enough to check them locally. In 2D, the
    // faces are in the edge list (and the face list is empty).
    auto &ncmesh = *mesh.ncmesh;
    hanging = (ncmesh.GetEdgeList().slaves.Size() > 0 ||
               (mesh.Dimension() == 3 && ncmesh.GetFaceList().slaves.Size() > 0));
  }
  Mpi::GlobalMax(1, &hanging, mesh.GetComm());
  return hanging;
}

namespace
{

// Reference element topology for the parent of a refined element: vertex coordinates and
// the vertex lists of edges and faces, in MFEM's local ordering.
struct ReferenceTopology
{
  std::vector<std::array<double, 3>> verts;
  std::vector<std::vector<int>> edges, faces;
};

const ReferenceTopology &GetReferenceTopology(mfem::Geometry::Type geom)
{
  static std::array<std::unique_ptr<ReferenceTopology>, mfem::Geometry::NumGeom> topo;
  auto &t = topo[geom];
  if (!t)
  {
    t = std::make_unique<ReferenceTopology>();
    const mfem::IntegrationRule &ir = *mfem::Geometries.GetVertices(geom);
    for (int i = 0; i < ir.GetNPoints(); i++)
    {
      const auto &ip = ir.IntPoint(i);
      t->verts.push_back({ip.x, ip.y, ip.z});
    }
    // Elements of the mesh may come from a memory pool (mfem::Mesh::NewElement), so use
    // separately allocated ones.
    std::unique_ptr<mfem::Element> el;
    switch (geom)
    {
      case mfem::Geometry::TRIANGLE:
        el = std::make_unique<mfem::Triangle>();
        break;
      case mfem::Geometry::SQUARE:
        el = std::make_unique<mfem::Quadrilateral>();
        break;
      case mfem::Geometry::TETRAHEDRON:
        el = std::make_unique<mfem::Tetrahedron>();
        break;
      case mfem::Geometry::CUBE:
        el = std::make_unique<mfem::Hexahedron>();
        break;
      case mfem::Geometry::PRISM:
        el = std::make_unique<mfem::Wedge>();
        break;
      case mfem::Geometry::PYRAMID:
        el = std::make_unique<mfem::Pyramid>();
        break;
      default:
        MFEM_ABORT("Unsupported element geometry for interior boundary sides!");
    }
    for (int j = 0; j < el->GetNEdges(); j++)
    {
      const int *ev = el->GetEdgeVertices(j);
      t->edges.push_back({ev[0], ev[1]});
    }
    if (mfem::Geometry::Dimension[geom] == 3)
    {
      for (int k = 0; k < el->GetNFaces(); k++)
      {
        const int *fv = el->GetFaceVertices(k);
        t->faces.emplace_back(fv, fv + el->GetNFaceVertices(k));
      }
    }
  }
  return *t;
}

using Point = std::array<double, 3>;

bool SamePoint(const Point &p, const Point &q)
{
  constexpr double tol = 1.0e-10;
  return std::abs(p[0] - q[0]) < tol && std::abs(p[1] - q[1]) < tol &&
         std::abs(p[2] - q[2]) < tol;
}

Point Sub(const Point &p, const Point &q)
{
  return {p[0] - q[0], p[1] - q[1], p[2] - q[2]};
}

Point Cross(const Point &a, const Point &b)
{
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

double Dot(const Point &a, const Point &b)
{
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

// Point on the (closed) segment [a, b].
bool OnSegment(const Point &p, const Point &a, const Point &b)
{
  constexpr double tol = 1.0e-10;
  const auto ab = Sub(b, a), ap = Sub(p, a);
  const auto c = Cross(ab, ap);
  if (Dot(c, c) > tol * tol * Dot(ab, ab))
  {
    return false;
  }
  const double t = Dot(ap, ab) / Dot(ab, ab);
  return t > -tol && t < 1.0 + tol;
}

// Point on the plane of a (planar) reference element face. Since the point lies in the
// reference element, it then lies on the face.
bool OnFacePlane(const Point &p, const std::vector<Point> &face)
{
  constexpr double tol = 1.0e-10;
  const auto n = Cross(Sub(face[1], face[0]), Sub(face[2], face[0]));
  return std::abs(Dot(n, Sub(p, face[0]))) < tol * std::sqrt(Dot(n, n));
}

}  // namespace

namespace
{

// See InheritCrackSides, with the geometries of the fine elements, and those of the coarse
// elements when given (empty otherwise).
CrackSides InheritCrackSides(int dim, const std::vector<mfem::Geometry::Type> &fine_geoms,
                             const mfem::CoarseFineTransformations &cf,
                             const CrackSides &coarse_sides,
                             std::vector<mfem::Geometry::Type> coarse_geoms = {})
{
  const int ne = static_cast<int>(fine_geoms.size());
  MFEM_VERIFY(cf.embeddings.Size() >= ne,
              "Invalid coarse-to-fine transformations for interior boundary sides!");

  // The embeddings of mfem::Mesh::GetRefinementTransforms give the geometry of the fine
  // element, but the point matrices are those of the parent geometry, which differ for the
  // tetrahedra of a refined pyramid: a parent is a pyramid if any of its fine elements is,
  // and otherwise has their geometry.
  const bool find_coarse_geoms = coarse_geoms.empty();
  if (find_coarse_geoms)
  {
    coarse_geoms.assign(coarse_sides.split.size(), mfem::Geometry::INVALID);
  }
  MFEM_VERIFY(coarse_geoms.size() == coarse_sides.split.size(),
              "Invalid coarse element geometries for interior boundary sides!");
  for (int e = 0; e < ne; e++)
  {
    const int parent = cf.embeddings[e].parent;
    MFEM_VERIFY(parent >= 0 && static_cast<std::size_t>(parent) < coarse_geoms.size(),
                "Invalid parent element for interior boundary sides!");
    if (find_coarse_geoms && coarse_geoms[parent] != mfem::Geometry::PYRAMID)
    {
      coarse_geoms[parent] = fine_geoms[e];
    }
  }

  CrackSides sides;
  sides.Reset(ne);
  std::vector<Point> pts, sub, face_pts;
  for (int e = 0; e < ne; e++)
  {
    const auto &emb = cf.embeddings[e];
    sides.side[e] = coarse_sides.side[emb.parent];
    const std::uint32_t coarse_split = coarse_sides.split[emb.parent];
    if (!coarse_split)
    {
      continue;
    }
    const auto coarse_geom = coarse_geoms[emb.parent];
    const auto &ct = GetReferenceTopology(coarse_geom);
    const int nv_c = static_cast<int>(ct.verts.size());
    const int ne_c = static_cast<int>(ct.edges.size());
    const auto &ft = GetReferenceTopology(fine_geoms[e]);
    const int nv_f = static_cast<int>(ft.verts.size());
    const int ne_f = static_cast<int>(ft.edges.size());

    // The vertices of the fine element are the first columns of its point matrix (which
    // has as many columns as the parent geometry has vertices).
    MFEM_VERIFY(static_cast<int>(emb.matrix) < cf.point_matrices[coarse_geom].SizeK() &&
                    cf.point_matrices[coarse_geom].SizeJ() >= nv_f,
                "Unexpected refinement point matrix for interior boundary sides!");
    const mfem::DenseMatrix &pm = cf.point_matrices[coarse_geom](emb.matrix);
    pts.resize(nv_f);
    for (int i = 0; i < nv_f; i++)
    {
      pts[i] = {pm(0, i), (pm.Height() > 1) ? pm(1, i) : 0.0,
                (pm.Height() > 2) ? pm(2, i) : 0.0};
    }

    // Local index of the smallest entity of the parent containing all given points (the
    // vertices of a fine element entity), or -1 when the entity is interior to the parent.
    auto ParentEntity = [&](const std::vector<Point> &x) -> int
    {
      if (x.size() == 1)
      {
        for (int i = 0; i < nv_c; i++)
        {
          if (SamePoint(x[0], ct.verts[i]))
          {
            return i;
          }
        }
      }
      for (int j = 0; j < ne_c; j++)
      {
        const auto &a = ct.verts[ct.edges[j][0]], &b = ct.verts[ct.edges[j][1]];
        if (std::all_of(x.begin(), x.end(),
                        [&](const Point &p) { return OnSegment(p, a, b); }))
        {
          return nv_c + j;
        }
      }
      for (std::size_t k = 0; k < ct.faces.size(); k++)
      {
        face_pts.clear();
        for (auto v : ct.faces[k])
        {
          face_pts.push_back(ct.verts[v]);
        }
        if (std::all_of(x.begin(), x.end(),
                        [&](const Point &p) { return OnFacePlane(p, face_pts); }))
        {
          return nv_c + ne_c + static_cast<int>(k);
        }
      }
      return -1;
    };

    // Set the flags of the fine element entity with local index b.
    auto Inherit = [&](const std::vector<Point> &x, int b)
    {
      const int pb = ParentEntity(x);
      if (pb < 0)
      {
        return;  // Interior entities are never constrained
      }
      if ((coarse_split >> pb) & 1u)
      {
        sides.split[e] |= (std::uint32_t(1) << b);
        sides.SetVersion(e, b, coarse_sides.GetVersion(emb.parent, pb));
        sides.SetCarrier(e, b, coarse_sides.GetCarrier(emb.parent, pb));
      }
    };

    for (int i = 0; i < nv_f; i++)
    {
      sub.assign(1, pts[i]);
      Inherit(sub, i);
    }
    if (dim > 1)
    {
      for (int j = 0; j < ne_f; j++)
      {
        sub.assign({pts[ft.edges[j][0]], pts[ft.edges[j][1]]});
        Inherit(sub, nv_f + j);
      }
    }
    if (dim == 3)
    {
      for (std::size_t k = 0; k < ft.faces.size(); k++)
      {
        sub.clear();
        for (auto v : ft.faces[k])
        {
          sub.push_back(pts[v]);
        }
        Inherit(sub, nv_f + ne_f + static_cast<int>(k));
      }
    }
  }
  return sides;
}

std::vector<mfem::Geometry::Type> GetElementGeometries(const mfem::Mesh &mesh)
{
  std::vector<mfem::Geometry::Type> geoms(mesh.GetNE());
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    geoms[e] = mesh.GetElementGeometry(e);
  }
  return geoms;
}

}  // namespace

CrackSides InheritCrackSides(const mfem::Mesh &fine_mesh,
                             const mfem::CoarseFineTransformations &cf,
                             const CrackSides &coarse_sides)
{
  return InheritCrackSides(fine_mesh.Dimension(), GetElementGeometries(fine_mesh), cf,
                           coarse_sides);
}

namespace
{

// Local codimension-1 entity (face in 3D, edge in 2D) of the reference element of the given
// geometry on which all the given points lie, or -1 if there is none.
int FindReferenceFacet(mfem::Geometry::Type geom, const std::vector<Point> &x)
{
  const auto &t = GetReferenceTopology(geom);
  if (mfem::Geometry::Dimension[geom] == 3)
  {
    std::vector<Point> face_pts;
    for (std::size_t k = 0; k < t.faces.size(); k++)
    {
      face_pts.clear();
      for (auto v : t.faces[k])
      {
        face_pts.push_back(t.verts[v]);
      }
      if (std::all_of(x.begin(), x.end(),
                      [&](const Point &p) { return OnFacePlane(p, face_pts); }))
      {
        return static_cast<int>(k);
      }
    }
  }
  else
  {
    for (std::size_t j = 0; j < t.edges.size(); j++)
    {
      const auto &a = t.verts[t.edges[j][0]], &b = t.verts[t.edges[j][1]];
      if (std::all_of(x.begin(), x.end(),
                      [&](const Point &p) { return OnSegment(p, a, b); }))
      {
        return static_cast<int>(j);
      }
    }
  }
  return -1;
}

// Local vertices of the local codimension-1 entity f of the reference element.
const std::vector<int> &GetReferenceFacetVertices(mfem::Geometry::Type geom, int f)
{
  const auto &t = GetReferenceTopology(geom);
  return (mfem::Geometry::Dimension[geom] == 3) ? t.faces[f] : t.edges[f];
}

// Measure of a segment, triangle, or (planar) quadrilateral with the given vertices.
double Measure(const std::vector<Point> &x)
{
  if (x.size() == 2)
  {
    const auto d = Sub(x[1], x[0]);
    return std::sqrt(Dot(d, d));
  }
  const auto n = (x.size() == 3) ? Cross(Sub(x[1], x[0]), Sub(x[2], x[0]))
                                 : Cross(Sub(x[2], x[0]), Sub(x[3], x[1]));
  return 0.5 * std::sqrt(Dot(n, n));
}

// Codimension-1 entity of a root element containing a codimension-1 entity of a local
// element: the root element, its local entity (-1 if none), and the fraction of the root
// element entity covered by the local element entity.
struct RootFacet
{
  int root, facet;
  double fraction;
};

// The root element entity containing the local codimension-1 entity f of the local element
// e, from the root transformations of the mesh.
RootFacet GetRootFacet(const mfem::Mesh &mesh, const mfem::CoarseFineTransformations &cf,
                       int e, int f)
{
  const auto &emb = cf.embeddings[e];
  const auto root_geom = static_cast<mfem::Geometry::Type>(emb.geom);
  const mfem::DenseMatrix &pm = cf.point_matrices[root_geom](emb.matrix);
  std::vector<Point> x;
  for (auto v : GetReferenceFacetVertices(mesh.GetElementGeometry(e), f))
  {
    x.push_back(
        {pm(0, v), (pm.Height() > 1) ? pm(1, v) : 0.0, (pm.Height() > 2) ? pm(2, v) : 0.0});
  }
  const int facet = FindReferenceFacet(root_geom, x);
  if (facet < 0)
  {
    return {emb.parent, -1, 0.0};
  }
  const auto &t = GetReferenceTopology(root_geom);
  std::vector<Point> y;
  for (auto v : GetReferenceFacetVertices(root_geom, facet))
  {
    y.push_back(t.verts[v]);
  }
  return {emb.parent, facet, Measure(x) / Measure(y)};
}

// Gather lists of values of all processes on the root process.
template <typename T>
std::vector<T> GatherOnRoot(MPI_Comm comm, const std::vector<T> &local)
{
  const int num_procs = Mpi::Size(comm);
  int count = static_cast<int>(local.size());
  std::vector<int> counts(Mpi::Root(comm) ? num_procs : 0), displs(counts.size(), 0);
  MPI_Gather(&count, 1, MPI_INT, counts.data(), 1, MPI_INT, 0, comm);
  for (std::size_t p = 1; p < counts.size(); p++)
  {
    displs[p] = displs[p - 1] + counts[p - 1];
  }
  std::vector<T> global(counts.empty() ? 0 : displs.back() + counts.back());
  MPI_Gatherv(local.data(), count, mpi::DataType<T>(), global.data(), counts.data(),
              displs.data(), mpi::DataType<T>(), 0, comm);
  return global;
}

// The sides of a coarse element (split entities, versions, carriers, and side label), as
// integers for communication.
constexpr int sides_stride = 7;

void PackSides(const CrackSides &sides, int e, std::int64_t *entry)
{
  entry[0] = sides.split[e];
  for (int w = 0; w < 4; w++)
  {
    entry[1 + w] = sides.version[e][w];
  }
  entry[5] = static_cast<std::int64_t>(sides.carrier[e]);
  entry[6] = sides.side[e];
}

void UnpackSides(const std::int64_t *entry, CrackSides &sides, int e)
{
  sides.split[e] = static_cast<std::uint32_t>(entry[0]);
  for (int w = 0; w < 4; w++)
  {
    sides.version[e][w] = static_cast<std::uint32_t>(entry[1 + w]);
  }
  sides.carrier[e] = static_cast<std::uint64_t>(entry[5]);
  sides.side[e] = entry[6];
}

// Contiguous blocks of root elements held by each process (see RootCrackSides).
void SetRootOffsets(int num_roots, int num_procs, std::vector<int> &offsets)
{
  offsets.resize(num_procs + 1);
  for (int p = 0; p <= num_procs; p++)
  {
    offsets[p] = static_cast<int>(static_cast<std::int64_t>(num_roots) * p / num_procs);
  }
}

}  // namespace

bool DistributeRootCrackSides(const mfem::ParMesh &mesh, const CrackSides &sides,
                              RootCrackSides &root_sides)
{
  // Send the sides of each local element, with its root element, to the process holding
  // the sides of that root element.
  MPI_Comm comm = mesh.GetComm();
  const int num_procs = Mpi::Size(comm), rank = Mpi::Rank(comm), ne = mesh.GetNE();
  mfem::CoarseFineTransformations cf;
  mesh.ncmesh->GetRootTransforms(cf);
  SetRootOffsets(mesh.ncmesh->GetNumRootElements(), num_procs, root_sides.offsets);
  constexpr int stride = sides_stride + 1;
  std::vector<int> elems(ne), send_counts(num_procs, 0), recv_counts(num_procs);
  std::iota(elems.begin(), elems.end(), 0);
  std::sort(elems.begin(), elems.end(), [&cf](int a, int b)
            { return cf.embeddings[a].parent < cf.embeddings[b].parent; });
  std::vector<std::int64_t> send(stride * static_cast<std::size_t>(ne));
  for (int i = 0; i < ne; i++)
  {
    const int e = elems[i], r = cf.embeddings[e].parent;
    const auto it =
        std::upper_bound(root_sides.offsets.begin(), root_sides.offsets.end(), r);
    send_counts[std::distance(root_sides.offsets.begin(), it) - 1] += stride;
    send[stride * static_cast<std::size_t>(i)] = r;
    PackSides(sides, e, send.data() + stride * static_cast<std::size_t>(i) + 1);
  }
  MPI_Alltoall(send_counts.data(), 1, MPI_INT, recv_counts.data(), 1, MPI_INT, comm);
  std::vector<int> send_displs(num_procs, 0), recv_displs(num_procs, 0);
  for (int p = 1; p < num_procs; p++)
  {
    send_displs[p] = send_displs[p - 1] + send_counts[p - 1];
    recv_displs[p] = recv_displs[p - 1] + recv_counts[p - 1];
  }
  const int num_local = root_sides.offsets[rank + 1] - root_sides.offsets[rank];
  std::vector<std::int64_t> recv(recv_displs.back() + recv_counts.back());

  // Each root element must be an element of exactly one process (the caller checks the
  // number of elements of the mesh, which can still be nonconforming without being its
  // own coarsest mesh).
  int ok = (recv.size() == stride * static_cast<std::size_t>(num_local));
  Mpi::GlobalMin(1, &ok, comm);
  if (!ok)
  {
    return false;
  }
  MPI_Alltoallv(send.data(), send_counts.data(), send_displs.data(), MPI_INT64_T,
                recv.data(), recv_counts.data(), recv_displs.data(), MPI_INT64_T, comm);
  root_sides.sides.Reset(num_local);
  for (int i = 0; i < num_local; i++)
  {
    const std::int64_t *entry = recv.data() + stride * static_cast<std::size_t>(i);
    UnpackSides(entry + 1, root_sides.sides,
                static_cast<int>(entry[0]) - root_sides.offsets[rank]);
  }
  return true;
}

bool ComputeRootCrackSides(const mfem::ParMesh &cmesh,
                           const mfem::Array<int> &bdr_attr_marker,
                           RootCrackSides &root_sides)
{
  // The face information of mfem::ParMesh requires the face neighbor data.
  auto &mesh = const_cast<mfem::ParMesh &>(cmesh);
  MPI_Comm comm = mesh.GetComm();
  const int dim = mesh.Dimension();
  MFEM_VERIFY(mesh.Nonconforming(),
              "Interior boundary sides of root elements require a nonconforming mesh!");
  auto &ncmesh = *mesh.ncmesh;
  const int num_roots = ncmesh.GetNumRootElements();
  mfem::CoarseFineTransformations cf;
  ncmesh.GetRootTransforms(cf);
  mesh.ExchangeFaceNbrData();

  // The faces of the root elements carrying a marked boundary attribute, and those on the
  // exterior boundary, from the faces of the local elements lying on them (as pairs of the
  // root element and its local face, with the fraction of the root element face covered by
  // marked faces). Interior boundaries must be unions of faces of the root elements.
  int valid = 1;
  std::vector<int> sheet, exterior;
  std::vector<double> sheet_fraction;
  auto Append = [&](std::vector<int> &list, int e, int f)
  {
    const auto [root, facet, fraction] = GetRootFacet(mesh, cf, e, f);
    valid = valid && (facet >= 0);
    list.push_back(root);
    list.push_back(facet);
    return fraction;
  };
  for (int be = 0; be < mesh.GetNBE(); be++)
  {
    const int attr = mesh.GetBdrAttribute(be);
    if (attr > 0 && attr <= bdr_attr_marker.Size() && bdr_attr_marker[attr - 1])
    {
      int e, info;
      mesh.GetBdrElementAdjacentElement(be, e, info);
      sheet_fraction.push_back(Append(sheet, e, info / 64));
    }
  }
  for (int f = 0; f < mesh.GetNumFaces(); f++)
  {
    const auto finfo = mesh.GetFaceInformation(f);
    if (finfo.IsBoundary())
    {
      Append(exterior, finfo.element[0].index, finfo.element[0].local_face_id);
    }
  }
  Mpi::GlobalMin(1, &valid, comm);
  if (!valid)
  {
    return false;
  }
  const auto global_sheet = GatherOnRoot(comm, sheet);
  const auto global_sheet_fraction = GatherOnRoot(comm, sheet_fraction);
  const auto global_exterior = GatherOnRoot(comm, exterior);

  // Rebuild the coarsest mesh on the root process, topologically (the sides do not depend
  // on the vertex coordinates), with the root elements in order and boundary elements for
  // the marked faces. Without hanging vertices, its boundary faces are the exterior
  // boundary of the domain.
  CrackSides all_sides;
  if (Mpi::Root(comm))
  {
    mfem::Mesh root_mesh(dim, 0, num_roots, 0, dim);
    std::unordered_map<int, int> node_vertex;
    std::vector<std::vector<int>> root_vertices(num_roots);
    mfem::Array<int> nodes;
    const double origin[3] = {0.0, 0.0, 0.0};
    for (int r = 0; r < num_roots; r++)
    {
      ncmesh.GetElementCornerNodes(r, nodes);
      for (auto node : nodes)
      {
        auto [it, inserted] = node_vertex.try_emplace(node, root_mesh.GetNV());
        if (inserted)
        {
          root_mesh.AddVertex(origin);
        }
        root_vertices[r].push_back(it->second);
      }
      const auto &el = ncmesh.GetElement(r);
      auto *root = root_mesh.NewElement(el.Geom());
      root->SetVertices(root_vertices[r].data());
      root->SetAttribute(el.GetAttribute());
      root_mesh.AddElement(root);
    }
    std::map<std::vector<int>, double> facets;  // Covered fraction of each marked face
    for (std::size_t i = 0; i < global_sheet.size(); i += 2)
    {
      const int r = global_sheet[i], k = global_sheet[i + 1];
      const auto geom = ncmesh.GetElement(r).Geom();
      std::vector<int> v;
      for (auto lv : GetReferenceFacetVertices(geom, k))
      {
        v.push_back(root_vertices[r][lv]);
      }
      std::vector<int> key(v);
      std::sort(key.begin(), key.end());
      auto [it, inserted] = facets.try_emplace(key, 0.0);
      it->second += global_sheet_fraction[i / 2];
      if (inserted)
      {
        auto *facet =
            root_mesh.NewElement((dim == 3) ? ((v.size() == 3) ? mfem::Geometry::TRIANGLE
                                                               : mfem::Geometry::SQUARE)
                                            : mfem::Geometry::SEGMENT);
        facet->SetVertices(v.data());
        facet->SetAttribute(1);
        root_mesh.AddBdrElement(facet);
      }
    }
    root_mesh.FinalizeTopology(false);

    // The marked faces of the root elements must be covered by marked faces (at least once:
    // boundary elements may be duplicated).
    for (const auto &[key, fraction] : facets)
    {
      valid = valid && (fraction > 1.0 - 1.0e-8);
    }

    // The faces of the rebuilt mesh with a single element must be exterior faces, and
    // conversely, which fails for root elements with hanging vertices.
    std::set<std::pair<int, int>> exterior_facets;
    for (std::size_t i = 0; i < global_exterior.size(); i += 2)
    {
      exterior_facets.emplace(global_exterior[i], global_exterior[i + 1]);
    }
    std::size_t num_boundary = 0;
    for (int f = 0; f < root_mesh.GetNumFaces() && valid; f++)
    {
      int e1, e2, inf1, inf2;
      root_mesh.GetFaceElements(f, &e1, &e2);
      root_mesh.GetFaceInfos(f, &inf1, &inf2);
      if (e2 < 0)
      {
        num_boundary++;
        valid = exterior_facets.count({e1, inf1 / 64}) > 0;
      }
    }
    valid = valid && (num_boundary == exterior_facets.size());
    if (valid)
    {
      mfem::Array<int> partitioning(num_roots), marker(1);
      partitioning = 0;
      marker = 1;
      mfem::ParMesh root_pmesh(MPI_COMM_SELF, root_mesh, partitioning.HostRead());
      all_sides = ComputeCrackSides(root_pmesh, marker);
    }
  }
  Mpi::Broadcast(1, &valid, 0, comm);
  if (!valid)
  {
    return false;
  }

  // Distribute the sides of the root elements in contiguous blocks.
  const int num_procs = Mpi::Size(comm);
  SetRootOffsets(num_roots, num_procs, root_sides.offsets);
  std::vector<int> counts(num_procs), displs(num_procs);
  for (int p = 0; p < num_procs; p++)
  {
    counts[p] = sides_stride * (root_sides.offsets[p + 1] - root_sides.offsets[p]);
    displs[p] = sides_stride * root_sides.offsets[p];
  }
  std::vector<std::int64_t> send;
  if (Mpi::Root(comm))
  {
    send.resize(sides_stride * static_cast<std::size_t>(num_roots));
    for (int r = 0; r < num_roots; r++)
    {
      PackSides(all_sides, r, send.data() + sides_stride * static_cast<std::size_t>(r));
    }
  }
  const int rank = Mpi::Rank(comm);
  const int num_local = root_sides.offsets[rank + 1] - root_sides.offsets[rank];
  std::vector<std::int64_t> recv(sides_stride * static_cast<std::size_t>(num_local));
  MPI_Scatterv(send.data(), counts.data(), displs.data(), MPI_INT64_T, recv.data(),
               counts[rank], MPI_INT64_T, 0, comm);
  root_sides.sides.Reset(num_local);
  for (int i = 0; i < num_local; i++)
  {
    UnpackSides(recv.data() + sides_stride * static_cast<std::size_t>(i), root_sides.sides,
                i);
  }
  return true;
}

CrackSides InheritRootCrackSides(const mfem::ParMesh &mesh,
                                 const RootCrackSides &root_sides)
{
  MPI_Comm comm = mesh.GetComm();
  const int num_procs = Mpi::Size(comm), rank = Mpi::Rank(comm);
  MFEM_VERIFY(mesh.Nonconforming() &&
                  static_cast<int>(root_sides.offsets.size()) == num_procs + 1 &&
                  root_sides.offsets.back() == mesh.ncmesh->GetNumRootElements(),
              "Interior boundary sides of root elements do not match the mesh!");
  mfem::CoarseFineTransformations cf;
  mesh.ncmesh->GetRootTransforms(cf);
  const int ne = mesh.GetNE();

  // Request the sides of the root elements of the local elements from the processes
  // holding them.
  std::vector<int> roots(ne);
  for (int e = 0; e < ne; e++)
  {
    roots[e] = cf.embeddings[e].parent;
  }
  std::sort(roots.begin(), roots.end());
  roots.erase(std::unique(roots.begin(), roots.end()), roots.end());
  std::vector<int> send_counts(num_procs, 0), recv_counts(num_procs);
  for (auto r : roots)
  {
    const auto it =
        std::upper_bound(root_sides.offsets.begin(), root_sides.offsets.end(), r);
    send_counts[std::distance(root_sides.offsets.begin(), it) - 1]++;
  }
  MPI_Alltoall(send_counts.data(), 1, MPI_INT, recv_counts.data(), 1, MPI_INT, comm);
  std::vector<int> send_displs(num_procs, 0), recv_displs(num_procs, 0);
  for (int p = 1; p < num_procs; p++)
  {
    send_displs[p] = send_displs[p - 1] + send_counts[p - 1];
    recv_displs[p] = recv_displs[p - 1] + recv_counts[p - 1];
  }
  std::vector<int> requests(recv_displs.back() + recv_counts.back());
  MPI_Alltoallv(roots.data(), send_counts.data(), send_displs.data(), MPI_INT,
                requests.data(), recv_counts.data(), recv_displs.data(), MPI_INT, comm);

  // Answer the requests, and receive the sides of the root elements of the local elements,
  // in the order of the sorted list of root elements.
  std::vector<std::int64_t> answers(sides_stride * requests.size()),
      received(sides_stride * roots.size());
  for (std::size_t i = 0; i < requests.size(); i++)
  {
    const int r = requests[i] - root_sides.offsets[rank];
    MFEM_ASSERT(r >= 0 && r < static_cast<int>(root_sides.sides.split.size()),
                "Invalid request for the sides of a root element!");
    PackSides(root_sides.sides, r, answers.data() + sides_stride * i);
  }
  for (int p = 0; p < num_procs; p++)
  {
    send_counts[p] *= sides_stride;
    send_displs[p] *= sides_stride;
    recv_counts[p] *= sides_stride;
    recv_displs[p] *= sides_stride;
  }
  MPI_Alltoallv(answers.data(), recv_counts.data(), recv_displs.data(), MPI_INT64_T,
                received.data(), send_counts.data(), send_displs.data(), MPI_INT64_T, comm);
  CrackSides coarse_sides;
  coarse_sides.Reset(roots.size());
  std::vector<mfem::Geometry::Type> coarse_geoms(roots.size());
  for (std::size_t i = 0; i < roots.size(); i++)
  {
    UnpackSides(received.data() + sides_stride * i, coarse_sides, static_cast<int>(i));
    coarse_geoms[i] = mesh.ncmesh->GetElement(roots[i]).Geom();
  }

  // Inherit the sides from the root elements, numbered locally.
  for (int e = 0; e < ne; e++)
  {
    auto &emb = cf.embeddings[e];
    emb.parent = static_cast<int>(std::distance(
        roots.begin(), std::lower_bound(roots.begin(), roots.end(), emb.parent)));
  }
  return InheritCrackSides(mesh.Dimension(), GetElementGeometries(mesh), cf, coarse_sides,
                           std::move(coarse_geoms));
}

}  // namespace mesh

namespace fem
{

void GetElementDofEntities(const mfem::FiniteElementSpace &fespace, int e,
                           mfem::Array<int> &entities)
{
  // Mirrors the DOF layout of mfem::FiniteElementSpace::GetElementDofs: vertex DOFs, edge
  // DOFs, face DOFs (3D), and interior DOFs.
  const mfem::Mesh &mesh = *fespace.GetMesh();
  const mfem::FiniteElementCollection &fec = *fespace.FEColl();
  const int dim = mesh.Dimension();
  const auto geom = mesh.GetElementGeometry(e);
  const int order = fespace.GetElementOrder(e);
  const int nv_e = mfem::Geometry::NumVerts[geom];
  const int ne_e = (dim > 1) ? mfem::Geometry::NumEdges[geom] : 0;
  const int nvd = fec.GetNumDof(mfem::Geometry::POINT, order);
  const int ned = (dim > 1) ? fec.GetNumDof(mfem::Geometry::SEGMENT, order) : 0;
  const int nbd = (dim > 0) ? fec.GetNumDof(geom, order) : 0;
  mfem::Array<int> faces, orients;
  if (dim > 2 && fec.HasFaceDofs(geom, order))
  {
    mesh.GetElementFaces(e, faces, orients);
  }
  entities.SetSize(0);
  entities.Reserve(nvd * nv_e + ned * ne_e + nbd);
  for (int i = 0; i < nv_e; i++)
  {
    for (int j = 0; j < nvd; j++)
    {
      entities.Append(i);
    }
  }
  for (int i = 0; i < ne_e; i++)
  {
    for (int j = 0; j < ned; j++)
    {
      entities.Append(nv_e + i);
    }
  }
  for (int i = 0; i < faces.Size(); i++)
  {
    const int nfd = fec.GetNumDof(mesh.GetFaceGeometry(faces[i]), order);
    for (int j = 0; j < nfd; j++)
    {
      entities.Append(nv_e + ne_e + i);
    }
  }
  for (int j = 0; j < nbd; j++)
  {
    entities.Append(-1);
  }
}

void BuildBrokenProlongation(const mfem::ParMesh &mesh, mfem::HypreParMatrix &P,
                             const std::vector<int> &copy_ldofs,
                             const std::vector<int> &copy_offsets,
                             const std::vector<std::uint8_t> &copy_versions,
                             const std::vector<int> &num_versions,
                             BrokenProlongationMatrix &out)
{
  MPI_Comm comm = mesh.GetComm();
  const int vsize = P.Height(), tsize = P.Width();
  MFEM_VERIFY(static_cast<int>(num_versions.size()) == tsize &&
                  copy_offsets.size() == copy_ldofs.size() + 1,
              "Invalid copies for the prolongation of a broken space!");

  // Local column of the first copy of each true DOF with several versions.
  std::vector<int> copy_col(tsize, -1);
  int ncols = tsize;
  for (int t = 0; t < tsize; t++)
  {
    if (num_versions[t] > 1)
    {
      copy_col[t] = ncols;
      ncols += num_versions[t] - 1;
    }
  }
  out.num_versions = num_versions;
  out.copy_col = copy_col;
  const int nrows = vsize + static_cast<int>(copy_ldofs.size());
  {
    HYPRE_BigInt sizes[2] = {nrows, ncols};
    mfem::Array<HYPRE_BigInt> *offsets[2] = {&out.row_offsets, &out.col_offsets};
    mesh.GenerateOffsets(2, sizes, offsets);
  }
  const bool assumed = HYPRE_AssumedPartitionCheck();
  const int rank = Mpi::Rank(comm), nprocs = Mpi::Size(comm);
  const HYPRE_BigInt col_begin = out.col_offsets[assumed ? 0 : rank];
  const HYPRE_BigInt global_rows = out.row_offsets[assumed ? 2 : nprocs];
  const HYPRE_BigInt global_cols = out.col_offsets[assumed ? 2 : nprocs];

  // Global columns of the true DOFs of the off-diagonal columns of P, and of their first
  // copies (or -1), from the processes owning them, through the communication package of
  // P.
  hypre_ParCSRMatrix *hP = P;
  if (!hypre_ParCSRMatrixCommPkg(hP))
  {
    hypre_MatvecCommPkgCreate(hP);
  }
  hypre_ParCSRCommPkg *comm_pkg = hypre_ParCSRMatrixCommPkg(hP);
  const int num_sends = hypre_ParCSRCommPkgNumSends(comm_pkg);
  const int send_size = hypre_ParCSRCommPkgSendMapStart(comm_pkg, num_sends);
  const int num_cols_offd = hypre_CSRMatrixNumCols(hypre_ParCSRMatrixOffd(hP));
  std::vector<HYPRE_Complex> send(send_size), ghost_col(num_cols_offd),
      ghost_copy(num_cols_offd), ghost_versions(num_cols_offd);
  auto Exchange = [&](auto &&value, std::vector<HYPRE_Complex> &recv)
  {
    for (int k = 0; k < send_size; k++)
    {
      send[k] = value(hypre_ParCSRCommPkgSendMapElmt(comm_pkg, k));
    }
    auto *handle = hypre_ParCSRCommHandleCreate(1, comm_pkg, send.data(), recv.data());
    hypre_ParCSRCommHandleDestroy(handle);
  };
  Exchange([&](int j) { return static_cast<HYPRE_Complex>(col_begin + j); }, ghost_col);
  Exchange(
      [&](int j)
      {
        return (copy_col[j] >= 0) ? static_cast<HYPRE_Complex>(col_begin + copy_col[j])
                                  : HYPRE_Complex(-1.0);
      },
      ghost_copy);
  Exchange([&](int j) { return static_cast<HYPRE_Complex>(num_versions[j]); },
           ghost_versions);

  // Rows of the original and copied L-DOFs.
  P.HostRead();
  mfem::SparseMatrix diag, offd;
  HYPRE_BigInt *cmap;
  P.GetDiag(diag);
  P.GetOffd(offd, cmap);
  // The arrays of the CSR blocks are allocated with the host memory type of the device, as
  // they are owned and deallocated by the matrix.
  int *diag_i = mfem::Memory<int>(nrows + 1), *offd_i = mfem::Memory<int>(nrows + 1);
  std::vector<int> diag_j;
  std::vector<HYPRE_BigInt> offd_col;
  std::vector<double> diag_a, offd_a;
  diag_i[0] = offd_i[0] = 0;
  int num_invalid = 0;
  for (int r = 0; r < nrows; r++)
  {
    // Versions of the entries of the row (all 0 for an original L-DOF).
    const bool copy = (r >= vsize);
    const int i = copy ? copy_ldofs[r - vsize] : r;
    const std::uint8_t *ver =
        copy ? copy_versions.data() + copy_offsets[r - vsize] : nullptr;
    if (copy)
    {
      const int n = ((diag.Height() > 0) ? diag.GetI()[i + 1] - diag.GetI()[i] : 0) +
                    ((offd.Height() > 0) ? offd.GetI()[i + 1] - offd.GetI()[i] : 0);
      if (copy_offsets[r - vsize + 1] - copy_offsets[r - vsize] != n)
      {
        num_invalid++;
        ver = nullptr;
      }
    }
    int entry = 0;
    if (diag.Height() > 0)
    {
      for (int k = diag.GetI()[i]; k < diag.GetI()[i + 1]; k++)
      {
        const int j = diag.GetJ()[k], v = ver ? ver[entry++] : 0;
        num_invalid += (v >= num_versions[j]);
        diag_j.push_back((v > 0 && v < num_versions[j]) ? copy_col[j] + v - 1 : j);
        diag_a.push_back(diag.GetData()[k]);
      }
    }
    if (offd.Height() > 0)
    {
      for (int k = offd.GetI()[i]; k < offd.GetI()[i + 1]; k++)
      {
        const int c = offd.GetJ()[k], v = ver ? ver[entry++] : 0;
        const bool valid = (v < std::lround(ghost_versions[c]));
        num_invalid += !valid;
        const double g = (v > 0 && valid) ? ghost_copy[c] + v - 1 : ghost_col[c];
        offd_col.push_back(static_cast<HYPRE_BigInt>(g));
        offd_a.push_back(offd.GetData()[k]);
      }
    }
    diag_i[r + 1] = static_cast<int>(diag_j.size());
    offd_i[r + 1] = static_cast<int>(offd_col.size());
  }
  P.HypreRead();
  Mpi::GlobalSum(1, &num_invalid, comm);
  MFEM_VERIFY(num_invalid == 0, "Invalid versions of the true DOFs of "
                                    << num_invalid
                                    << " entries of the prolongation of a broken space!");

  // Off-diagonal block with its own (sorted) column map.
  out.col_map = offd_col;
  std::sort(out.col_map.begin(), out.col_map.end());
  out.col_map.erase(std::unique(out.col_map.begin(), out.col_map.end()), out.col_map.end());
  const int diag_nnz = static_cast<int>(diag_j.size()),
            offd_nnz = static_cast<int>(offd_col.size());
  int *diag_jj = mfem::Memory<int>(diag_nnz), *offd_jj = mfem::Memory<int>(offd_nnz);
  double *diag_aa = mfem::Memory<double>(diag_nnz),
         *offd_aa = mfem::Memory<double>(offd_nnz);
  std::copy(diag_j.begin(), diag_j.end(), diag_jj);
  std::copy(diag_a.begin(), diag_a.end(), diag_aa);
  std::copy(offd_a.begin(), offd_a.end(), offd_aa);
  for (std::size_t k = 0; k < offd_col.size(); k++)
  {
    offd_jj[k] = static_cast<int>(
        std::lower_bound(out.col_map.begin(), out.col_map.end(), offd_col[k]) -
        out.col_map.begin());
  }
  auto *new_diag = new mfem::SparseMatrix(diag_i, diag_jj, diag_aa, nrows, ncols);
  auto *new_offd = new mfem::SparseMatrix(offd_i, offd_jj, offd_aa, nrows,
                                          static_cast<int>(out.col_map.size()));
  out.P = std::make_unique<mfem::HypreParMatrix>(
      comm, global_rows, global_cols, out.row_offsets.GetData(), out.col_offsets.GetData(),
      new_diag, new_offd, out.col_map.data(), true);
}

}  // namespace fem

}  // namespace palace
