// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "substructuremesh.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <utility>
#include <fmt/format.h>
#include "fem/substructure.hpp"
#include "fem/substructuremodel.hpp"
#include "utils/communication.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"
#include "utils/outputdir.hpp"

namespace palace
{

std::string RegionMeshPath(const std::string &model_path)
{
  std::filesystem::path p(model_path);
  return p.replace_filename(p.stem().string() + "_region.mesh").string();
}

std::string InterfaceMeshPath(const std::string &model_path)
{
  std::filesystem::path p(model_path);
  return p.replace_filename(p.stem().string() + "_interface.msh").string();
}

namespace
{

// The format version of the collar a model holds (see SplitRegionMesh).
constexpr int kCollarVersion = 2;

// A face by its sorted vertices.
using FaceKey = std::array<int, 4>;
FaceKey MakeFaceKey(const int *v, int n)
{
  FaceKey k;
  k.fill(-1);
  std::copy(v, v + n, k.begin());
  std::sort(k.begin(), k.begin() + n);
  return k;
}

int GeometricOrder(const mfem::Mesh &mesh)
{
  return mesh.GetNodes() ? mesh.GetNodes()->FESpace()->GetMaxElementOrder() : 1;
}

// Copy the nodes of element e of src to element dst_e of the nodes of another mesh, of the
// same vertices (so of the same local nodes, at geometric order 2 at most).
void CopyElementNodes(const mfem::Mesh &src, int e, mfem::GridFunction &dst, int dst_e)
{
  mfem::Array<int> vdofs, dst_vdofs;
  mfem::Vector values;
  src.GetNodes()->FESpace()->GetElementVDofs(e, vdofs);
  src.GetNodes()->GetSubVector(vdofs, values);
  dst.FESpace()->GetElementVDofs(dst_e, dst_vdofs);
  dst.SetSubVector(dst_vdofs, values);
}

// A point's coordinates in 3D: the storage of a vertex of a mesh in 2D has a third
// coordinate, which is not set.
std::array<double, 3> Position(const double *x, int sdim)
{
  return {x[0], (sdim > 1) ? x[1] : 0.0, (sdim > 2) ? x[2] : 0.0};
}

// The position of vertex v of a serial mesh: of its node in a curved mesh, whose vertices
// may not be set (as in the serial mesh of a parallel one).
std::array<double, 3> VertexPosition(const mfem::Mesh &mesh, int v)
{
  if (const mfem::GridFunction *nodes = mesh.GetNodes())
  {
    mfem::Array<int> vdofs;
    nodes->FESpace()->GetVertexVDofs(v, vdofs);
    std::array<double, 3> x = {0.0, 0.0, 0.0};
    for (int d = 0; d < std::min(vdofs.Size(), 3); d++)
    {
      x[d] = (*nodes)(vdofs[d]);
    }
    return x;
  }
  return Position(mesh.GetVertex(v), mesh.SpaceDimension());
}

double Distance(const std::array<double, 3> &a, const std::array<double, 3> &b)
{
  return std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
}

// Points, to find those within a tolerance of a point (of which there can be several: the
// copies of a vertex on a cracked boundary).
class NearPoints
{
  std::vector<std::array<double, 3>> points;
  std::vector<int> order;  // by the first coordinate
  double tol;

public:
  NearPoints(std::vector<std::array<double, 3>> points, double tol)
    : points(std::move(points)), order(this->points.size()), tol(tol)
  {
    std::iota(order.begin(), order.end(), 0);
    std::ranges::sort(order, [&](int a, int b)
                      { return this->points[a][0] < this->points[b][0]; });
  }

  // The points within the tolerance of x, the nearest first.
  std::vector<int> Near(const std::array<double, 3> &x) const
  {
    auto it = std::lower_bound(order.begin(), order.end(), x[0] - tol,
                               [&](int p, double v) { return points[p][0] < v; });
    std::vector<int> near;
    for (; it != order.end() && points[*it][0] <= x[0] + tol; ++it)
    {
      if (Distance(points[*it], x) <= tol)
      {
        near.push_back(*it);
      }
    }
    std::ranges::sort(near, [&](int a, int b)
                      { return Distance(points[a], x) < Distance(points[b], x); });
    return near;
  }
};

// The nodes of a face of nc corners in Gmsh's order (its corners, then at order 2 the
// midpoints of the edges from each corner, and a quadrilateral's center), oriented the
// other way: from the same first corner, or for a segment from its other end.
std::vector<int> ReversedFace(const std::vector<int> &ids, int nc)
{
  std::vector<int> r(ids);
  if (nc == 2)
  {
    std::swap(r[0], r[1]);
    return r;
  }
  for (int i = 1; i < nc; i++)
  {
    r[i] = ids[nc - i];
  }
  if (static_cast<int>(ids.size()) > nc)
  {
    for (int i = 0; i < nc; i++)
    {
      r[nc + i] = ids[nc + (nc - 1 - i) % nc];
    }
  }
  return r;
}

// The nodes of a face of nc corners in Gmsh's order (see ReversedFace), from its least
// corner on: a segment, whose ends give its orientation, as it is.
std::vector<int> FaceFromLeastCorner(const std::vector<int> &ids, int nc)
{
  if (nc == 2)
  {
    return ids;
  }
  const int k =
      static_cast<int>(std::min_element(ids.begin(), ids.begin() + nc) - ids.begin());
  std::vector<int> r(ids);
  for (int i = 0; i < nc; i++)
  {
    r[i] = ids[(k + i) % nc];
    if (static_cast<int>(ids.size()) > nc)
    {
      r[nc + i] = ids[nc + (k + i) % nc];
    }
  }
  return r;
}

// Print Γ, the faces of a serial mesh between an element of the region and one of the
// environment, as SplitRegionMesh describes it, in the mesh's coordinates. Its nodes are
// the mesh's vertices and, at order 2, the midpoints of its edges and of the quadrilateral
// faces, the nodes within 1e-9 of Γ's extent of each other being one (the copies of a
// vertex on a cracked boundary, 1e-12 of the smallest element apart by default).
template <typename InRegion>
void PrintInterfaceMesh(std::ostream &out, mfem::Mesh &mesh, const InRegion &in_region,
                        int attribute, double length_unit, int order)
{
  const int geom_order = GeometricOrder(mesh);
  MFEM_VERIFY(geom_order <= 2, "No interface is written at geometric order 3 or more!");
  // The nodes by the mesh entity (dimension, index) they are the vertex or midpoint of.
  std::map<std::array<int, 2>, int> index;
  std::vector<std::array<double, 3>> nodes;
  std::vector<std::pair<int, std::vector<int>>> faces;
  std::vector<int> corners;
  mfem::Array<int> fv, fe, fo;
  mfem::Vector x, center;
  for (int f = 0; f < mesh.GetNumFaces(); f++)
  {
    int e1, e2;
    mesh.GetFaceElements(f, &e1, &e2);
    if (e1 < 0 || e2 < 0 || in_region(e1) == in_region(e2))
    {
      continue;
    }
    const auto geom = mesh.GetFaceGeometry(f);
    const mfem::IntegrationRule &ref = *mfem::Geometries.GetVertices(geom);
    mfem::ElementTransformation &T = *mesh.GetFaceTransformation(f);
    std::vector<int> ids;
    auto node = [&](std::array<int, 2> key, const mfem::IntegrationPoint &ip)
    {
      const auto [it, added] = index.try_emplace(key, static_cast<int>(nodes.size()) + 1);
      if (added)
      {
        T.Transform(ip, x);
        nodes.push_back({x(0), x(1), (x.Size() > 2) ? x(2) : 0.0});
      }
      ids.push_back(it->second);
    };
    mesh.GetFaceVertices(f, fv);
    for (int i = 0; i < fv.Size(); i++)
    {
      node({0, fv[i]}, ref.IntPoint(i));
    }
    if (geom_order == 2 && geom == mfem::Geometry::SEGMENT)
    {
      node({1, f}, mfem::Geometries.GetCenter(geom));
    }
    else if (geom_order == 2)
    {
      // Gmsh's edges are MFEM's: between the vertices j and j + 1.
      mesh.GetFaceEdges(f, fe, fo);
      for (int j = 0; j < fe.Size(); j++)
      {
        const auto &a = ref.IntPoint(j), &b = ref.IntPoint((j + 1) % fe.Size());
        mfem::IntegrationPoint mid;
        mid.Set2(0.5 * (a.x + b.x), 0.5 * (a.y + b.y));
        node({1, fe[j]}, mid);
      }
      if (geom == mfem::Geometry::SQUARE)
      {
        node({2, f}, mfem::Geometries.GetCenter(geom));
      }
    }
    const int type = (geom == mfem::Geometry::SEGMENT)    ? ((geom_order == 1) ? 1 : 8)
                     : (geom == mfem::Geometry::TRIANGLE) ? ((geom_order == 1) ? 2 : 9)
                                                          : ((geom_order == 1) ? 3 : 10);
    // The face's normal, by the right-hand rule on its corners, out of the region: toward
    // the face from the center of its element of the region.
    const int nc = fv.Size();
    const auto &p0 = nodes[ids[0] - 1], &p1 = nodes[ids[1] - 1];
    std::array<double, 3> normal{p1[1] - p0[1], p0[0] - p1[0], 0.0};
    if (nc > 2)
    {
      const auto &p2 = nodes[ids[2] - 1];
      const std::array<double, 3> u{p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]},
          w{p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]};
      normal = {u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2],
                u[0] * w[1] - u[1] * w[0]};
    }
    mesh.GetElementCenter(in_region(e1) ? e1 : e2, center);
    double side = 0.0;
    for (int d = 0; d < 3; d++)
    {
      double c = 0.0;
      for (int i = 0; i < nc; i++)
      {
        c += nodes[ids[i] - 1][d] / nc;
      }
      side += normal[d] * (c - ((d < center.Size()) ? center(d) : 0.0));
    }
    faces.emplace_back(type, (side < 0.0) ? ReversedFace(ids, nc) : std::move(ids));
    corners.push_back(nc);
  }

  // The copies of a node (on a cracked boundary across Γ) are one: the first of them, by
  // their coordinates.
  double extent = 0.0;
  for (const auto &p : nodes)
  {
    for (double c : p)
    {
      extent = std::max(extent, std::abs(c));
    }
  }
  std::vector<int> ranked(nodes.size());
  std::iota(ranked.begin(), ranked.end(), 0);
  std::ranges::sort(ranked, [&](int a, int b) { return nodes[a] < nodes[b]; });
  const NearPoints near(nodes, 1.0e-9 * extent);
  std::vector<int> rank(nodes.size()), merged(nodes.size(), -1);
  for (std::size_t i = 0; i < ranked.size(); i++)
  {
    rank[ranked[i]] = static_cast<int>(i);
  }
  std::vector<int> kept;  // the nodes written, by their coordinates
  for (int n : ranked)
  {
    for (int m : near.Near(nodes[n]))
    {
      if (merged[m] >= 0 && rank[m] < rank[n])
      {
        merged[n] = merged[m];
        break;
      }
    }
    if (merged[n] < 0)
    {
      merged[n] = static_cast<int>(kept.size()) + 1;
      kept.push_back(n);
    }
  }

  // Γ's numbering and order: the nodes by their coordinates, the faces by their nodes.
  std::vector<std::pair<std::vector<int>, std::pair<int, std::vector<int>>>> sorted;
  for (std::size_t f = 0; f < faces.size(); f++)
  {
    auto &[type, ids] = faces[f];
    for (int &id : ids)
    {
      id = merged[id - 1];
    }
    ids = FaceFromLeastCorner(ids, corners[f]);
    std::vector<int> key(ids.begin(), ids.begin() + corners[f]);
    std::ranges::sort(key);
    sorted.push_back({std::move(key), {type, std::move(ids)}});
  }
  std::ranges::sort(sorted);
  out.precision(std::numeric_limits<double>::max_digits10);
  out << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n";
  out << "$PalaceInterface\nversion " << kInterfaceMeshVersion << "\ngeometric_order "
      << geom_order << "\norder " << order << "\nlength_unit " << length_unit
      << "\n$EndPalaceInterface\n";
  out << "$PhysicalNames\n1\n"
      << mesh.Dimension() - 1 << " " << attribute << " \"interface\"\n$EndPhysicalNames\n";
  out << "$Nodes\n" << kept.size() << "\n";
  for (std::size_t n = 0; n < kept.size(); n++)
  {
    const auto &p = nodes[kept[n]];
    out << n + 1 << " " << p[0] << " " << p[1] << " " << p[2] << "\n";
  }
  out << "$EndNodes\n$Elements\n" << sorted.size() << "\n";
  for (std::size_t f = 0; f < sorted.size(); f++)
  {
    const auto &[type, ids] = sorted[f].second;
    out << f + 1 << " " << type << " 2 " << attribute << " 1";
    for (int n : ids)
    {
      out << " " << n;
    }
    out << "\n";
  }
  out << "$EndElements\n";
}

// The vertex of a serial mesh that each vertex is a copy of: the first of the vertices of
// boundary elements of the cracked attributes within 1e-9 of the mesh's extent of each
// other, as the crack of an interior boundary makes them (1e-12 of the smallest element
// apart by default), and the vertex itself otherwise.
std::vector<int> UncrackedVertices(const mfem::Mesh &mesh, const std::vector<int> &cracked)
{
  std::vector<int> first(mesh.GetNV());
  std::iota(first.begin(), first.end(), 0);
  std::vector<char> on_crack(mesh.GetNV(), 0);
  mfem::Array<int> v;
  for (int be = 0; be < mesh.GetNBE(); be++)
  {
    if (std::ranges::find(cracked, mesh.GetBdrAttribute(be)) != cracked.end())
    {
      mesh.GetBdrElementVertices(be, v);
      for (int i : v)
      {
        on_crack[i] = 1;
      }
    }
  }
  std::vector<int> vertices;
  std::vector<std::array<double, 3>> points;
  double extent = 0.0;
  for (int i = 0; i < mesh.GetNV(); i++)
  {
    const auto x = VertexPosition(mesh, i);
    for (double c : x)
    {
      extent = std::max(extent, std::abs(c));
    }
    if (on_crack[i])
    {
      vertices.push_back(i);
      points.push_back(x);
    }
  }
  const NearPoints near(points, 1.0e-9 * extent);
  for (std::size_t k = 0; k < vertices.size(); k++)
  {
    for (int m : near.Near(points[k]))
    {
      first[vertices[k]] = std::min(first[vertices[k]], first[vertices[m]]);
    }
  }
  return first;
}

// A mesh of the given elements of a serial mesh and of the given boundary elements (taking
// the attribute given with each, if positive), with the mesh's vertices they use (each
// mesh vertex v as first[v]) and, for a curved mesh, each element's nodes (at geometric
// order 2 at most).
mfem::Mesh CopyElements(const mfem::Mesh &mesh, const std::vector<int> &elements,
                        const std::vector<std::pair<const mfem::Element *, int>> &bdr,
                        const std::vector<int> &first)
{
  std::vector<int> index(mesh.GetNV(), -1), vertex;
  auto number = [&](const mfem::Element *el)
  {
    const int *v = el->GetVertices();
    for (int i = 0; i < el->GetNVertices(); i++)
    {
      if (index[first[v[i]]] < 0)
      {
        index[first[v[i]]] = static_cast<int>(vertex.size());
        vertex.push_back(first[v[i]]);
      }
    }
  };
  for (int e : elements)
  {
    number(mesh.GetElement(e));
  }
  for (const auto &[el, attribute] : bdr)
  {
    number(el);
  }
  const int sdim = mesh.SpaceDimension();
  mfem::Mesh out(mesh.Dimension(), static_cast<int>(vertex.size()),
                 static_cast<int>(elements.size()), static_cast<int>(bdr.size()), sdim);
  for (int v : vertex)
  {
    const auto x = VertexPosition(mesh, v);
    out.AddVertex(x.data());
  }
  auto add = [&](const mfem::Element *el, bool boundary, int attribute)
  {
    mfem::Element *dup = el->Duplicate(&out);
    int *dv = dup->GetVertices();
    for (int i = 0; i < dup->GetNVertices(); i++)
    {
      dv[i] = index[first[dv[i]]];
    }
    if (attribute > 0)
    {
      dup->SetAttribute(attribute);
    }
    boundary ? out.AddBdrElement(dup) : out.AddElement(dup);
  };
  for (int e : elements)
  {
    add(mesh.GetElement(e), false, 0);
  }
  for (const auto &[el, attribute] : bdr)
  {
    add(el, true, attribute);
  }
  out.FinalizeTopology(false);
  out.Finalize(false, false);
  if (const mfem::GridFunction *nodes = mesh.GetNodes())
  {
    out.SetCurvature(GeometricOrder(mesh), false, sdim, nodes->FESpace()->GetOrdering());
    for (std::size_t i = 0; i < elements.size(); i++)
    {
      CopyElementNodes(mesh, elements[i], *out.GetNodes(), static_cast<int>(i));
    }
  }
  return out;
}

std::string PrintMesh(const mfem::Mesh &mesh)
{
  std::ostringstream out;
  out << std::scientific;
  out.precision(std::numeric_limits<double>::max_digits10);
  mesh.Print(out);
  return out.str();
}

}  // namespace

RegionMeshParts SplitRegionMesh(mfem::Mesh &mesh, const std::vector<int> &region_attributes,
                                const std::vector<char> &collar, int interface_attribute,
                                int plain_attribute, int order, double length_unit,
                                const std::vector<int> &cracked)
{
  MFEM_VERIFY(GeometricOrder(mesh) <= 2,
              "The mesh of the region is split off a mesh of geometric order 2 at most!");
  auto in_region = [&](int e)
  {
    return e >= 0 && std::ranges::find(region_attributes, mesh.GetAttribute(e)) !=
                         region_attributes.end();
  };
  auto in_collar = [&](int e) { return e >= 0 && !in_region(e) && collar[e]; };
  RegionMeshParts parts;
  {
    std::ostringstream out;
    PrintInterfaceMesh(out, mesh, in_region, interface_attribute, length_unit, order);
    parts.interface = out.str();
  }

  // The boundary elements written: once on the same vertices (of the uncracked mesh) with
  // the same attribute, and those of plain_attribute not between two elements written.
  const std::vector<int> first = UncrackedVertices(mesh, cracked);
  std::vector<char> bdr_written(mesh.GetNBE(), 0);
  {
    std::set<std::vector<int>> seen;  // the attribute, then the sorted vertices
    mfem::Array<int> v;
    for (int be = 0; be < mesh.GetNBE(); be++)
    {
      int e1, e2;
      mesh.GetFaceElements(mesh.GetBdrElementFaceIndex(be), &e1, &e2);
      const int attribute = mesh.GetBdrAttribute(be);
      if (plain_attribute > 0 && attribute == plain_attribute &&
          (in_region(e1) || in_collar(e1)) && (in_region(e2) || in_collar(e2)))
      {
        continue;
      }
      mesh.GetBdrElementVertices(be, v);
      std::vector<int> key;
      for (int i : v)
      {
        key.push_back(first[i]);
      }
      std::ranges::sort(key);
      key.insert(key.begin(), attribute);
      bdr_written[be] = seen.insert(key).second;
    }
  }
  std::vector<int> face_bdr(mesh.GetNumFaces(), -1);
  for (int be = 0; be < mesh.GetNBE(); be++)
  {
    if (bdr_written[be])
    {
      face_bdr[mesh.GetBdrElementFaceIndex(be)] = be;
    }
  }

  // The region, with its boundary elements but on Γ, where its faces take Γ's attribute;
  // the collar, with its boundary elements, and Γ's attribute on its faces toward the rest
  // of the environment without one.
  std::vector<int> region, collar_elements;
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    if (in_region(e))
    {
      region.push_back(e);
    }
    else if (in_collar(e))
    {
      collar_elements.push_back(e);
    }
  }
  std::vector<std::pair<const mfem::Element *, int>> region_bdr, collar_bdr;
  for (int be = 0; be < mesh.GetNBE(); be++)
  {
    if (!bdr_written[be])
    {
      continue;
    }
    int e1, e2;
    mesh.GetFaceElements(mesh.GetBdrElementFaceIndex(be), &e1, &e2);
    const bool gamma = e1 >= 0 && e2 >= 0 && in_region(e1) != in_region(e2);
    if ((in_region(e1) || in_region(e2)) && !gamma)
    {
      region_bdr.emplace_back(mesh.GetBdrElement(be), 0);
    }
    if (in_collar(e1) || in_collar(e2))
    {
      collar_bdr.emplace_back(mesh.GetBdrElement(be), 0);
    }
  }
  for (int f = 0; f < mesh.GetNumFaces(); f++)
  {
    int e1, e2;
    mesh.GetFaceElements(f, &e1, &e2);
    if (e1 < 0 || e2 < 0)
    {
      continue;
    }
    if (in_region(e1) != in_region(e2))
    {
      region_bdr.emplace_back(mesh.GetFace(f), interface_attribute);
    }
    else if (in_collar(e1) != in_collar(e2) && face_bdr[f] < 0)
    {
      collar_bdr.emplace_back(mesh.GetFace(f), interface_attribute);
    }
  }
  parts.region = CopyElements(mesh, region, region_bdr, first);
  parts.collar = fmt::format("palace_collar {:d} {:d}\n", kCollarVersion,
                             collar_elements.empty() ? 0 : 1);
  if (!collar_elements.empty())
  {
    parts.collar += PrintMesh(CopyElements(mesh, collar_elements, collar_bdr, first));
  }
  return parts;
}

RegionMeshRecords WriteRegionMesh(const std::string &model_path,
                                  mfem::ParFiniteElementSpace &fespace,
                                  const std::vector<int> &region_attributes,
                                  const std::vector<int> &environment_attributes,
                                  const std::vector<char> &keep, double length_scale,
                                  double length_unit, const std::vector<int> &cracked,
                                  const std::vector<char> &plain_bdr)
{
  const auto &parent = *fespace.GetParMesh();
  MPI_Comm comm = parent.GetComm();
  MFEM_VERIFY(!parent.Nonconforming(),
              "The mesh of the region is written from a conforming mesh only!");
  if (const int geom_order = GeometricOrder(parent); geom_order > 2)
  {
    Mpi::Warning(comm,
                 "No mesh of the region or interface is written for a mesh of geometric "
                 "order {:d} (2 at most): online runs need the full mesh!\n",
                 geom_order);
    return {};
  }

  // On a copy of the mesh, the environment elements touching the kept DOFs (the collar)
  // take shifted attributes, by which the serial mesh tells them, and get theirs back.
  mfem::Vector tmark(fespace.GetTrueVSize()), lmark(fespace.GetVSize());
  for (int i = 0; i < fespace.GetTrueVSize(); i++)
  {
    tmark(i) = keep[i] ? 1.0 : 0.0;
  }
  fespace.Dof_TrueDof_Matrix()->Mult(tmark, lmark);
  const double *lm = lmark.HostRead();
  mfem::ParMesh mesh(parent);
  const int shift = mesh.attributes.Size() ? mesh.attributes.Max() : 0;
  mfem::Array<int> dofs;
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    if (std::ranges::find(environment_attributes, parent.GetAttribute(e)) ==
        environment_attributes.end())
    {
      continue;
    }
    fespace.GetElementDofs(e, dofs);
    if (std::any_of(dofs.begin(), dofs.end(),
                    [&](int d) { return lm[d >= 0 ? d : -1 - d] != 0.0; }))
    {
      mesh.SetAttribute(e, parent.GetAttribute(e) + shift);
    }
  }
  // Γ's attribute, after the largest of the mesh, which the plain boundary elements take.
  const int interface_attribute =
      (parent.bdr_attributes.Size() ? parent.bdr_attributes.Max() : 0) + 1;
  int plain = std::ranges::any_of(plain_bdr, [](char c) { return c; });
  Mpi::GlobalMax(1, &plain, comm);
  if (plain)
  {
    for (int be = 0; be < static_cast<int>(plain_bdr.size()); be++)
    {
      if (plain_bdr[be])
      {
        mesh.SetBdrAttribute(be, interface_attribute);
      }
    }
  }
  mesh.SetAttributes();

  // The serial mesh is gathered on rank 0 (a parallel submesh can duplicate entities shared
  // between ranks that hold few of its elements).
  mfem::Mesh smesh = mesh.GetSerialMesh(0);
  RegionMeshRecords records;
  records.written = true;
  std::string region_text;
  if (Mpi::Root(comm))
  {
    std::vector<char> collar(smesh.GetNE(), 0);
    for (int e = 0; e < smesh.GetNE(); e++)
    {
      if (smesh.GetAttribute(e) > shift)
      {
        collar[e] = 1;
        smesh.SetAttribute(e, smesh.GetAttribute(e) - shift);
      }
    }
    smesh.SetAttributes();
    mesh::DimensionalizeMesh(smesh, length_scale);
    auto parts = SplitRegionMesh(smesh, region_attributes, collar, interface_attribute,
                                 plain ? interface_attribute : 0,
                                 fespace.GetMaxElementOrder(), length_unit, cracked);
    region_text = PrintMesh(parts.region);
    records.interface = std::move(parts.interface);
    records.collar = std::move(parts.collar);
  }
  WriteRootOutputFile(InterfaceMeshPath(model_path), comm,
                      [&](std::ostream &out) { out << records.interface; });
  WriteRootOutputFile(RegionMeshPath(model_path), comm,
                      [&](std::ostream &out) { out << region_text; });
  return records;
}

void AppendRegionMeshRecords(const std::string &model_path, MPI_Comm comm,
                             const RegionMeshRecords &records)
{
  using substructuring::ModelFile;
  ModelFile::AppendBytes(model_path, comm, substructuring::kModelInterfaceTag,
                         records.interface);
  ModelFile::AppendBytes(model_path, comm, substructuring::kModelCollarTag, records.collar);
}

std::optional<RegionMeshRecords> ReadRegionMeshRecords(const std::string &model_path)
{
  using substructuring::ModelFile;
  auto interface =
      ModelFile::ReadBytes(model_path, substructuring::kModelInterfaceTag, MPI_COMM_SELF);
  auto collar =
      ModelFile::ReadBytes(model_path, substructuring::kModelCollarTag, MPI_COMM_SELF);
  if (!interface || !collar)
  {
    return std::nullopt;
  }
  return RegionMeshRecords{std::move(*interface), std::move(*collar), true};
}

InterfaceFaces ParseInterface(const std::string &text)
{
  InterfaceFaces gamma;
  std::istringstream in(text);
  auto corners = [](int type)
  {
    switch (type)
    {
      case 1:
      case 8:
        return 2;
      case 2:
      case 9:
        return 3;
      case 3:
      case 10:
        return 4;
      default:
        return 0;
    }
  };
  bool nodes = false, faces = false;
  for (std::string line; std::getline(in, line);)
  {
    if (line == "$PalaceInterface")
    {
      for (std::string key; std::getline(in, line) && line != "$EndPalaceInterface";)
      {
        std::istringstream entry(line);
        entry >> key;
        if (key == "geometric_order")
        {
          entry >> gamma.geometric_order;
        }
      }
    }
    else if (line == "$Nodes")
    {
      std::size_t n = 0;
      in >> n;
      gamma.nodes.resize(n);
      for (auto &x : gamma.nodes)
      {
        int id;
        in >> id >> x[0] >> x[1] >> x[2];
      }
      nodes = static_cast<bool>(in);
    }
    else if (line == "$Elements")
    {
      std::size_t n = 0;
      in >> n;
      std::getline(in, line);
      for (std::size_t i = 0; i < n && std::getline(in, line); i++)
      {
        std::istringstream entry(line);
        int id, type, ntags, tag = 0;
        entry >> id >> type >> ntags;
        for (int t = 0; t < ntags; t++)
        {
          entry >> tag;
          gamma.attribute = (t == 0) ? tag : gamma.attribute;
        }
        auto &face = gamma.faces.emplace_back();
        for (int v; entry >> v;)
        {
          face.push_back(v - 1);
        }
        gamma.corners.push_back(corners(type));
        MFEM_VERIFY(gamma.corners.back() > 0 &&
                        static_cast<int>(face.size()) >= gamma.corners.back() &&
                        std::ranges::all_of(
                            face, [&](int v)
                            { return v >= 0 && v < static_cast<int>(gamma.nodes.size()); }),
                    "The interface of the substructuring model cannot be read!");
      }
      faces = static_cast<bool>(in);
    }
  }
  MFEM_VERIFY(nodes && faces && gamma.attribute > 0,
              "The interface of the substructuring model cannot be read!");
  return gamma;
}

bool RegionElementsOnly(const mfem::Mesh &mesh, const std::vector<int> &region_attributes)
{
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    if (std::ranges::find(region_attributes, mesh.GetAttribute(e)) ==
        region_attributes.end())
    {
      return false;
    }
  }
  return true;
}

std::unique_ptr<mfem::Mesh> AddRegionCollar(mfem::Mesh &mesh, const std::string &interface,
                                            const std::string &collar,
                                            const std::string &interface_path)
{
  const InterfaceFaces gamma = ParseInterface(interface);
  std::istringstream in(collar);
  std::string format;
  int version = 0, has_collar = -1;
  in >> format >> version >> has_collar;
  MFEM_VERIFY(in && format == "palace_collar" && version == kCollarVersion &&
                  (has_collar == 0 || has_collar == 1),
              "The collar of the substructuring model cannot be read!");
  std::optional<mfem::Mesh> src;
  if (has_collar)
  {
    in.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
    src.emplace(in, 1, 0, false);
  }
  const int dim = mesh.Dimension(), sdim = mesh.SpaceDimension();
  MFEM_VERIFY(mesh.Conforming() &&
                  (!src || (src->Dimension() == dim && src->SpaceDimension() == sdim &&
                            src->Conforming())),
              "The mesh of the region and the model's collar must be conforming, of the "
              "same dimensions!");
  const int order = GeometricOrder(mesh);
  MFEM_VERIFY(order == gamma.geometric_order && (!src || order == GeometricOrder(*src)),
              "The geometric order of the mesh of the region ("
                  << order << ") is not that of the model's interface ("
                  << gamma.geometric_order << ", " << interface_path << ")!");
  MFEM_VERIFY(order <= 2, "The collar is added to meshes of geometric order 2 at most!");

  // The mesh's boundary faces by their sorted vertices, and their vertices by position.
  std::map<FaceKey, int> bdr_faces;
  std::vector<int> bdr_vertex;
  std::vector<std::array<double, 3>> bdr_position;
  std::vector<char> on_bdr(mesh.GetNV(), 0);
  double extent = 0.0;
  mfem::Array<int> fv;
  for (int f = 0; f < mesh.GetNumFaces(); f++)
  {
    int e1, e2;
    mesh.GetFaceElements(f, &e1, &e2);
    if (e2 >= 0)
    {
      continue;
    }
    mesh.GetFaceVertices(f, fv);
    bdr_faces.emplace(MakeFaceKey(fv.GetData(), fv.Size()), f);
    for (int v : fv)
    {
      if (!on_bdr[v])
      {
        on_bdr[v] = 1;
        bdr_vertex.push_back(v);
        bdr_position.push_back(Position(mesh.GetVertex(v), sdim));
        for (double x : bdr_position.back())
        {
          extent = std::max(extent, std::abs(x));
        }
      }
    }
  }
  const double tol = 1.0e-9 * extent;
  const NearPoints near(bdr_position, tol);
  auto here = [&](const std::array<double, 3> &x)
  { return fmt::format("({:.6g}, {:.6g}, {:.6g})", x[0], x[1], x[2]); };

  // Γ's faces: each a face of the mesh's boundary, on the vertices at its corners (any of
  // the copies of a vertex on a cracked boundary), and at geometric order 2 with its nodes.
  std::vector<char> gamma_face(mesh.GetNumFaces(), 0);
  std::optional<NearPoints> gamma_nodes;
  if (order == 2)
  {
    gamma_nodes.emplace(gamma.nodes, tol);
  }
  mfem::Vector x;
  for (std::size_t i = 0; i < gamma.faces.size(); i++)
  {
    const int nc = gamma.corners[i];
    std::array<double, 3> c = {0.0, 0.0, 0.0};
    std::vector<std::vector<int>> candidates(nc);
    for (int k = 0; k < nc; k++)
    {
      const auto &p = gamma.nodes[gamma.faces[i][k]];
      for (int d = 0; d < 3; d++)
      {
        c[d] += p[d] / nc;
      }
      for (int n : near.Near(p))
      {
        candidates[k].push_back(bdr_vertex[n]);
      }
    }
    int face = -1;
    std::vector<int> pick(nc, 0), v(nc);
    while (face < 0)
    {
      bool exhausted = false;
      for (int k = 0; k < nc && !exhausted; k++)
      {
        exhausted = candidates[k].empty();
        v[k] = exhausted ? -1 : candidates[k][pick[k]];
      }
      if (exhausted)
      {
        break;
      }
      if (const auto it = bdr_faces.find(MakeFaceKey(v.data(), nc)); it != bdr_faces.end())
      {
        face = it->second;
        break;
      }
      int k = 0;
      for (; k < nc && ++pick[k] == static_cast<int>(candidates[k].size()); k++)
      {
        pick[k] = 0;
      }
      if (k == nc)
      {
        break;
      }
    }
    MFEM_VERIFY(face >= 0,
                "The mesh of the region does not hold the face of the model's interface "
                "(Gamma) at "
                    << here(c)
                    << " (in mesh length units): mesh the region against the interface ("
                    << interface_path
                    << ") as it is, not refined nor with its faces divided otherwise!");
    gamma_face[face] = 1;
    if (gamma_nodes)
    {
      // The nodes of the face at the midpoints of its edges (and a quadrilateral's center):
      // those of the interface.
      const auto geom = mesh.GetFaceGeometry(face);
      const mfem::IntegrationRule &ref = *mfem::Geometries.GetVertices(geom);
      mfem::ElementTransformation &T = *mesh.GetFaceTransformation(face);
      std::vector<mfem::IntegrationPoint> points;
      for (int j = 0; j < ref.GetNPoints(); j++)
      {
        const auto &a = ref.IntPoint(j), &b = ref.IntPoint((j + 1) % ref.GetNPoints());
        if (geom == mfem::Geometry::SEGMENT && j > 0)
        {
          break;
        }
        auto &mid = points.emplace_back();
        mid.Set2(0.5 * (a.x + b.x), 0.5 * (a.y + b.y));
      }
      if (geom == mfem::Geometry::SQUARE)
      {
        points.push_back(mfem::Geometries.GetCenter(geom));
      }
      for (const auto &ip : points)
      {
        T.Transform(ip, x);
        const auto p = Position(x.GetData(), x.Size());
        MFEM_VERIFY(!gamma_nodes->Near(p).empty(),
                    "The mesh of the region has a node on the face of the model's "
                    "interface (Gamma) at "
                        << here(c) << " (in mesh length units) at " << here(p)
                        << ", where the interface (" << interface_path
                        << ") has none: mesh the region against the interface as it is, "
                           "with its second-order nodes!");
      }
    }
  }
  for (int be = 0; be < mesh.GetNBE(); be++)
  {
    if (mesh.GetBdrAttribute(be) == gamma.attribute &&
        !gamma_face[mesh.GetBdrElementFaceIndex(be)])
    {
      mesh.GetBdrElementVertices(be, fv);
      MFEM_VERIFY(false, "The boundary attribute "
                             << gamma.attribute
                             << " of the model's interface (Gamma) is on a face of the "
                                "mesh of the region off the interface, at "
                             << here(Position(mesh.GetVertex(fv[0]), sdim))
                             << " (in mesh length units): number the boundary attributes "
                                "of a redesign above it!");
    }
  }

  // The collar's vertices: those on Γ are the mesh's (the nearest copy of a vertex on a
  // cracked boundary), the others are added after them. Γ's faces under the collar, which
  // become interior, are its boundary faces on the mesh's boundary faces.
  const int nv = mesh.GetNV();
  int added = 0;
  std::vector<int> index;
  std::set<int> covered;
  if (src)
  {
    index.resize(src->GetNV());
    for (int v = 0; v < src->GetNV(); v++)
    {
      const auto nearest = near.Near(Position(src->GetVertex(v), sdim));
      index[v] = nearest.empty() ? nv + added++ : bdr_vertex[nearest.front()];
    }
    std::vector<int> mapped;
    for (int f = 0; f < src->GetNumFaces(); f++)
    {
      int e1, e2;
      src->GetFaceElements(f, &e1, &e2);
      src->GetFaceVertices(f, fv);
      mapped.clear();
      for (int v : fv)
      {
        mapped.push_back(index[v]);
      }
      const auto it = (e2 < 0) ? bdr_faces.find(MakeFaceKey(mapped.data(), fv.Size()))
                               : bdr_faces.end();
      if (it == bdr_faces.end())
      {
        continue;
      }
      MFEM_VERIFY(gamma_face[it->second],
                  "The model's collar meets the mesh of the region off the interface "
                  "(Gamma), at "
                      << here(Position(src->GetVertex(fv[0]), sdim))
                      << " (in mesh length units)!");
      covered.insert(it->second);
    }
  }

  // The mesh's elements and the collar's; the mesh's boundary elements but those under the
  // collar, Γ's taking its attribute, a boundary element on each face of Γ without one, and
  // the collar's boundary elements.
  std::vector<int> face_bdr(mesh.GetNumFaces(), -1);
  for (int be = 0; be < mesh.GetNBE(); be++)
  {
    face_bdr[mesh.GetBdrElementFaceIndex(be)] = be;
  }
  // (The boundary elements are counted as they are added.)
  auto merged = std::make_unique<mfem::Mesh>(
      dim, nv + added, mesh.GetNE() + (src ? src->GetNE() : 0), 0, sdim);
  for (int v = 0; v < nv; v++)
  {
    merged->AddVertex(mesh.GetVertex(v));
  }
  if (src)
  {
    std::vector<const double *> coords(added);
    for (int v = 0; v < src->GetNV(); v++)
    {
      if (index[v] >= nv)
      {
        coords[index[v] - nv] = src->GetVertex(v);
      }
    }
    for (const double *c : coords)
    {
      merged->AddVertex(c);
    }
  }
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    merged->AddElement(mesh.GetElement(e)->Duplicate(merged.get()));
  }
  auto add_from_src = [&](const mfem::Element *el, bool bdr)
  {
    mfem::Element *dup = el->Duplicate(merged.get());
    int *v = dup->GetVertices();
    for (int i = 0; i < dup->GetNVertices(); i++)
    {
      v[i] = index[v[i]];
    }
    bdr ? merged->AddBdrElement(dup) : merged->AddElement(dup);
  };
  for (int e = 0; src && e < src->GetNE(); e++)
  {
    add_from_src(src->GetElement(e), false);
  }
  for (int be = 0; be < mesh.GetNBE(); be++)
  {
    const int f = mesh.GetBdrElementFaceIndex(be);
    if (covered.contains(f))
    {
      continue;
    }
    mfem::Element *dup = mesh.GetBdrElement(be)->Duplicate(merged.get());
    if (gamma_face[f])
    {
      dup->SetAttribute(gamma.attribute);
    }
    merged->AddBdrElement(dup);
  }
  for (int f = 0; f < mesh.GetNumFaces(); f++)
  {
    if (gamma_face[f] && face_bdr[f] < 0 && !covered.contains(f))
    {
      mfem::Element *dup = mesh.GetFace(f)->Duplicate(merged.get());
      dup->SetAttribute(gamma.attribute);
      merged->AddBdrElement(dup);
    }
  }
  for (int be = 0; src && be < src->GetNBE(); be++)
  {
    add_from_src(src->GetBdrElement(be), true);
  }
  merged->FinalizeTopology(false);
  merged->Finalize(false, false);

  // The nodes of a curved mesh, element by element.
  if (const mfem::GridFunction *nodes = mesh.GetNodes())
  {
    merged->SetCurvature(order, false, sdim, nodes->FESpace()->GetOrdering());
    mfem::GridFunction &merged_nodes = *merged->GetNodes();
    for (int e = 0; e < mesh.GetNE(); e++)
    {
      CopyElementNodes(mesh, e, merged_nodes, e);
    }
    for (int e = 0; src && src->GetNodes() && e < src->GetNE(); e++)
    {
      CopyElementNodes(*src, e, merged_nodes, mesh.GetNE() + e);
    }
  }
  return merged;
}

int AddModelCollar(std::unique_ptr<mfem::Mesh> &mesh, const IoData &iodata,
                   std::vector<int> *absent)
{
  const auto &sub = iodata.solver.substructuring;
  if (!sub || !sub->Online() || !RegionElementsOnly(*mesh, sub->region_attributes))
  {
    return 0;
  }
  const auto records = ReadRegionMeshRecords(sub->model_file);
  MFEM_VERIFY(records ||
                  substructuring::ModelFile::Read(sub->model_file, MPI_COMM_SELF).version >
                      0,
              "Cannot read the substructuring model \""
                  << sub->model_file << "\" (run offline first, without \"ModelFile\")!");
  MFEM_VERIFY(records,
              "The mesh holds the region only, and the substructuring model \""
                  << sub->model_file
                  << "\" holds no interface and collar for it (an offline run writes them "
                     "with the mesh of the region, from a conforming mesh of geometric "
                     "order 2 at most): run on the full mesh!");
  const int elements = mesh->GetNE();
  mesh = AddRegionCollar(*mesh, records->interface, records->collar,
                         InterfaceMeshPath(sub->model_file));
  const InterfaceFaces gamma = ParseInterface(records->interface);
  Mpi::Print("Mesh of the region alone: checked against the {:d} faces of the interface of "
             "the substructuring model, and added its collar ({:d} elements)\n",
             gamma.faces.size(), mesh->GetNE() - elements);
  if (absent)
  {
    // The environment's boundary attributes, which the model's record of the environment
    // lists, that the mesh lacks: their boundaries are in the model.
    using substructuring::ModelFile;
    absent->clear();
    const ModelFile file = ModelFile::Read(sub->model_file, MPI_COMM_SELF);
    if (const auto *r = file.Find(substructuring::kEnvironmentRecordTag))
    {
      if (const auto env = EnvironmentRecord::Deserialize(
              ModelFile::ReadPayload(sub->model_file, *r, MPI_COMM_SELF)))
      {
        std::set<int> present;
        for (int be = 0; be < mesh->GetNBE(); be++)
        {
          present.insert(mesh->GetBdrAttribute(be));
        }
        for (int a : env->bdr_attributes)
        {
          if (!present.contains(a))
          {
            absent->push_back(a);
          }
        }
      }
    }
  }
  return gamma.attribute;
}

}  // namespace palace
