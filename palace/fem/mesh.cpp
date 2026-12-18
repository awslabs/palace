// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "mesh.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <numeric>
#include <utility>
#include <ceed/backend.h>
#include "fem/brokenspace.hpp"
#include "fem/coefficient.hpp"
#include "fem/fespace.hpp"
#include "fem/libceed/integrator.hpp"
#include "utils/communication.hpp"
#include "utils/omp.hpp"

namespace palace
{

namespace
{

const auto &GetParentMesh(const mfem::ParMesh &mesh)
{
  // Get the parent mesh if the mesh is a boundary submesh (no submesh of submesh
  // capabilities, for now).
  const auto *submesh = dynamic_cast<const mfem::ParSubMesh *>(&mesh);
  if (submesh && submesh->GetFrom() == mfem::SubMesh::From::Boundary)
  {
    return *submesh->GetParent();
  }
  return mesh;
}

auto &GetParentMesh(mfem::ParMesh &mesh)
{
  return const_cast<mfem::ParMesh &>(
      GetParentMesh(const_cast<const mfem::ParMesh &>(mesh)));
}

auto GetBdrNeighborAttribute(int i, const mfem::ParMesh &mesh,
                             mfem::FaceElementTransformations &FET,
                             mfem::IsoparametricTransformation &T1,
                             mfem::IsoparametricTransformation &T2)
{
  // For internal boundaries, use the element which corresponds to the domain with lower
  // attribute number (ensures all boundary elements are aligned).
  BdrGridFunctionCoefficient::GetBdrElementNeighborTransformations(i, mesh, FET, T1, T2);
  return (FET.Elem2 && FET.Elem2->Attribute < FET.Elem1->Attribute) ? FET.Elem2->Attribute
                                                                    : FET.Elem1->Attribute;
}

auto BuildCeedAttributes(const mfem::ParMesh &mesh)
{
  // Set up sparse map from global domain attributes to local ones on this process.
  // Include ghost elements for all shared faces so we have their material properties
  // stored locally. New attributes for libCEED are contiguous and 1-based. Ghost elements
  // are read from the face-neighbor data (the shared face transformations crash for
  // nonconforming domain submeshes).
  std::unordered_map<int, int> loc_attr;
  int count = 0;
  for (int i = 0; i < mesh.GetNE(); i++)
  {
    const int attr = mesh.GetAttribute(i);
    if (!loc_attr.contains(attr))
    {
      loc_attr[attr] = ++count;
    }
  }
  for (const mfem::Element *el : mesh.face_nbr_elements)
  {
    const int attr = el->GetAttribute();
    if (!loc_attr.contains(attr))
    {
      loc_attr[attr] = ++count;
    }
  }
  // Handle empty mesh case - ensure loc_attr is never empty
  if (loc_attr.empty())
  {
    loc_attr[1] = 1;  // Add dummy attribute for empty mesh
  }
  return loc_attr;
}

auto BuildCeedBdrAttributes(const mfem::ParMesh &mesh)
{
  // Set up sparse map from global boundary attributes to local ones on this process. Each
  // original global boundary attribute maps to a key-value pairing of global domain
  // attributes which neighbor the given boundary and local boundary attributes. New
  // attributes for libCEED are contiguous and 1-based.
  std::unordered_map<int, std::unordered_map<int, int>> loc_bdr_attr;
  mfem::FaceElementTransformations FET;
  mfem::IsoparametricTransformation T1, T2;
  int count = 0;
  for (int i = 0; i < mesh.GetNBE(); i++)
  {
    const int attr = mesh.GetBdrAttribute(i);
    const int nbr_attr = GetBdrNeighborAttribute(i, mesh, FET, T1, T2);
    auto &bdr_attr_map = loc_bdr_attr[attr];
    if (!bdr_attr_map.contains(nbr_attr))
    {
      bdr_attr_map[nbr_attr] = ++count;
    }
  }
  // Handle empty mesh case - boundary attributes can remain empty
  return loc_bdr_attr;
}

auto GetElementIndices(const mfem::ParMesh &mesh, bool use_bdr, int start, int stop)
{
  // Count the number of elements of each type in the local mesh.
  std::unordered_map<mfem::Geometry::Type, int> counts;
  for (int i = start; i < stop; i++)
  {
    const auto geom = use_bdr ? mesh.GetBdrElementGeometry(i) : mesh.GetElementGeometry(i);
    auto it = counts.find(geom);
    if (it == counts.end())
    {
      counts[geom] = 1;
    }
    else
    {
      it->second++;
    }
  }

  // Populate the indices arrays for each element geometry.
  std::unordered_map<mfem::Geometry::Type, int> offsets;
  std::unordered_map<mfem::Geometry::Type, std::vector<int>> element_indices;
  for (const auto &[geom, count] : counts)
  {
    offsets[geom] = 0;
    element_indices[geom].resize(count);
  }
  for (int i = start; i < stop; i++)
  {
    const auto geom = use_bdr ? mesh.GetBdrElementGeometry(i) : mesh.GetElementGeometry(i);
    auto &offset = offsets[geom];
    auto &indices = element_indices[geom];
    indices[offset++] = i;
  }

  return element_indices;
}

// Return a function mapping a local domain element index to its libCEED domain attribute.
// For a boundary submesh using its parent mesh's attribute maps, the parent's boundary
// attribute maps are used instead. The transformation objects are used as scratch space by
// the returned function and must outlive it.
std::function<int(int)> GetCeedDomainAttributeMap(
    const mfem::ParMesh &mesh, const std::unordered_map<int, int> &loc_attr,
    const std::unordered_map<int, std::unordered_map<int, int>> &loc_bdr_attr,
    bool ceed_from_self, mfem::FaceElementTransformations &FET,
    mfem::IsoparametricTransformation &T1, mfem::IsoparametricTransformation &T2)
{
  if (!ceed_from_self)
  {
    if (const auto *submesh = dynamic_cast<const mfem::ParSubMesh *>(&mesh))
    {
      MFEM_VERIFY(submesh->GetFrom() == mfem::SubMesh::From::Boundary,
                  "Unexpected non-SubMesh object for BuildCeedGeomFactorData with Mesh "
                  "with (dim, space_dim) = ("
                      << mesh.Dimension() << ", " << mesh.SpaceDimension() << ")!");
      return [&mesh, &loc_bdr_attr, submesh, &FET, &T1, &T2](int i)
      {
        // Mesh is a boundary submesh with parent-based CEED data, so we use the
        // boundary attribute mappings from the parent mesh.
        const int attr = mesh.GetAttribute(i);
        const int nbr_attr = GetBdrNeighborAttribute(submesh->GetParentElementIDMap()[i],
                                                     *submesh->GetParent(), FET, T1, T2);
        MFEM_ASSERT(loc_bdr_attr.contains(attr) && loc_bdr_attr.at(attr).contains(nbr_attr),
                    "Missing libCEED boundary attribute for attribute " << attr << "!");
        return loc_bdr_attr.at(attr).at(nbr_attr);
      };
    }
  }
  // Non-submesh mesh, or submesh with self-rebuilt CEED data: use loc_attr directly.
  return [&mesh, &loc_attr](int i)
  {
    const int attr = mesh.GetAttribute(i);
    MFEM_ASSERT(loc_attr.contains(attr),
                "Missing libCEED domain attribute for attribute " << attr << "!");
    return loc_attr.at(attr);
  };
}

// Return a function mapping a local boundary element index to its libCEED boundary
// attribute. The transformation objects are used as scratch space by the returned function
// and must outlive it.
std::function<int(int)> GetCeedBdrAttributeMap(
    const mfem::ParMesh &mesh,
    const std::unordered_map<int, std::unordered_map<int, int>> &loc_bdr_attr,
    mfem::FaceElementTransformations &FET, mfem::IsoparametricTransformation &T1,
    mfem::IsoparametricTransformation &T2)
{
  return [&mesh, &loc_bdr_attr, &FET, &T1, &T2](int i)
  {
    const int attr = mesh.GetBdrAttribute(i);
    const int nbr_attr = GetBdrNeighborAttribute(i, mesh, FET, T1, T2);
    MFEM_ASSERT(loc_bdr_attr.contains(attr) && loc_bdr_attr.at(attr).contains(nbr_attr),
                "Missing libCEED boundary attribute for attribute " << attr << "!");
    return loc_bdr_attr.at(attr).at(nbr_attr);
  };
}

auto GetElementAttributes(const std::vector<int> &indices,
                          const std::function<int(int)> &GetCeedAttribute,
                          const std::vector<int> &active_attr)
{
  // Gather each attribute once while recording active positions in the original
  // geometry-type element list.
  Vector elem_attr(indices.size());
  std::vector<int> active_indices;
  active_indices.reserve(indices.size());
  for (std::size_t i = 0; i < indices.size(); i++)
  {
    const int attr = GetCeedAttribute(indices[i]);
    elem_attr[i] = attr;
    if (std::binary_search(active_attr.begin(), active_attr.end(), attr))
    {
      active_indices.push_back(static_cast<int>(i));
    }
  }
  return std::make_pair(std::move(active_indices), std::move(elem_attr));
}

// Positions of the affine elements of a mesh with second-order nodes: elements whose edge
// nodes are the midpoints of their vertices, to the rounding of the node coordinates.
std::vector<int> GetAffineElementPositions(const mfem::GridFunction &mesh_nodes,
                                           mfem::Geometry::Type geom,
                                           const std::vector<int> &indices)
{
  const mfem::FiniteElementSpace &fespace = *mesh_nodes.FESpace();
  const mfem::FiniteElement *fe = fespace.FEColl()->FiniteElementForGeometry(geom);
  if (!dynamic_cast<const mfem::H1_FECollection *>(fespace.FEColl()) || !fe ||
      fe->GetOrder() != 2)
  {
    return {};
  }
  const int dim = mfem::Geometry::Dimension[geom], num_dofs = fe->GetDof(),
            space_dim = fespace.GetVDim();
  const mfem::IntegrationRule &nodes = fe->GetNodes();
  mfem::Array<int> vdofs;
  mfem::Vector x;
  std::vector<int> affine;
  for (std::size_t k = 0; k < indices.size(); k++)
  {
    fespace.GetElementVDofs(indices[k], vdofs);
    mesh_nodes.GetSubVector(vdofs, x);
    double dev = 0.0;
    for (int i = dim + 1; i < num_dofs; i++)
    {
      const mfem::IntegrationPoint &ip = nodes.IntPoint(i);
      const double xi[3] = {ip.x, ip.y, ip.z};
      for (int d = 0; d < space_dim; d++)
      {
        double x_affine = x(d * num_dofs);
        for (int v = 1; v <= dim; v++)
        {
          x_affine += xi[v - 1] * (x(v + d * num_dofs) - x(d * num_dofs));
        }
        dev = std::max(dev, std::abs(x(i + d * num_dofs) - x_affine));
      }
    }
    if (dev <= 64.0 * std::numeric_limits<double>::epsilon() * x.Normlinf())
    {
      affine.push_back(static_cast<int>(k));
    }
  }
  return affine;
}

// Geometry data for the elements at the given positions in the full list of the data, with
// restrictions into its geometry factor vectors.
ceed::CeedGeomFactorData GetGeometryDataPart(Ceed ceed,
                                             const ceed::CeedGeomFactorData &data, int part,
                                             std::vector<int> &&positions,
                                             CeedVector affine_geom_data, CeedInt num_qpts)
{
  ceed::CeedGeomFactorData p;
  p.dim = data.dim;
  p.space_dim = data.space_dim;
  p.part = part;
  p.positions = std::move(positions);
  p.indices.reserve(p.positions.size());
  for (auto i : p.positions)
  {
    p.indices.push_back(data.indices[i]);
  }
  if (!data.active_indices.empty())
  {
    // The active subset of the part, as positions in its own list.
    auto active = data.active_indices.begin();
    for (std::size_t k = 0; k < p.positions.size(); k++)
    {
      while (active != data.active_indices.end() && *active < p.positions[k])
      {
        ++active;
      }
      if (active != data.active_indices.end() && *active == p.positions[k])
      {
        p.active_indices.push_back(static_cast<int>(k));
      }
    }
  }
  p.geom_data = nullptr;
  PalaceCeedCall(ceed, CeedVectorReferenceCopy(data.geom_data, &p.geom_data));
  if (affine_geom_data)
  {
    PalaceCeedCall(ceed, CeedVectorReferenceCopy(affine_geom_data, &p.affine_geom_data));
  }
  CeedInt geom_data_size, layout[3];
  CeedSize length;
  PalaceCeedCall(
      ceed, CeedElemRestrictionGetNumComponents(data.geom_data_restr, &geom_data_size));
  PalaceCeedCall(ceed, CeedElemRestrictionGetLVectorSize(data.geom_data_restr, &length));
  PalaceCeedCall(ceed, CeedElemRestrictionGetLLayout(data.geom_data_restr, layout));
  auto CreateRestriction = [&](const std::vector<int> &elements, CeedElemRestriction *restr)
  {
    std::vector<CeedInt> offsets(elements.size() * num_qpts);
    for (std::size_t k = 0; k < elements.size(); k++)
    {
      const CeedInt elem_offset = p.positions[elements[k]] * layout[2];
      for (CeedInt q = 0; q < num_qpts; q++)
      {
        offsets[k * num_qpts + q] = elem_offset + q * layout[0];
      }
    }
    PalaceCeedCall(ceed, CeedElemRestrictionCreate(ceed, elements.size(), num_qpts,
                                                   geom_data_size, layout[1], length,
                                                   CEED_MEM_HOST, CEED_COPY_VALUES,
                                                   offsets.data(), restr));
  };
  std::vector<int> all(p.positions.size());
  std::iota(all.begin(), all.end(), 0);
  CreateRestriction(all, &p.geom_data_restr);
  if (!p.active_indices.empty() && p.active_indices.size() < p.indices.size())
  {
    CreateRestriction(p.active_indices, &p.active_geom_data_restr);
  }
  return p;
}

void DestroyGeometryData(Ceed ceed, ceed::CeedGeomFactorData &data)
{
  PalaceCeedCall(ceed, CeedVectorDestroy(&data.geom_data));
  PalaceCeedCall(ceed, CeedElemRestrictionDestroy(&data.geom_data_restr));
  PalaceCeedCall(ceed, CeedElemRestrictionDestroy(&data.active_geom_data_restr));
  PalaceCeedCall(ceed, CeedVectorDestroy(&data.affine_geom_data));
  for (auto &part : data.parts)
  {
    DestroyGeometryData(ceed, part);
  }
}

auto AssembleGeometryData(Ceed ceed, mfem::Geometry::Type geom, std::vector<int> &indices,
                          std::vector<int> &active_indices,
                          const mfem::GridFunction &mesh_nodes, const Vector &elem_attr,
                          bool coords)
{
  const mfem::FiniteElementSpace &mesh_fespace = *mesh_nodes.FESpace();
  const mfem::Mesh &mesh = *mesh_fespace.GetMesh();

  ceed::CeedGeomFactorData data;
  data.dim = mfem::Geometry::Dimension[geom];
  data.space_dim = mesh.SpaceDimension();
  data.indices = std::move(indices);
  data.active_indices = std::move(active_indices);
  const std::size_t num_elem = data.indices.size();
  // Construct mesh node element restriction and basis.
  CeedElemRestriction mesh_restr =
      FiniteElementSpace::BuildCeedElemRestriction(mesh_fespace, ceed, geom, data.indices);
  CeedBasis mesh_basis = FiniteElementSpace::BuildCeedBasis(mesh_fespace, ceed, geom);
  CeedVector mesh_nodes_vec;
  ceed::InitCeedVector(mesh_nodes, ceed, &mesh_nodes_vec);
  CeedInt num_qpts;
  PalaceCeedCall(ceed, CeedBasisGetNumQuadraturePoints(mesh_basis, &num_qpts));

  // Construct element attribute element restriction and basis.
  CeedElemRestriction attr_restr;
  CeedBasis attr_basis;
  PalaceCeedCall(ceed, CeedElemRestrictionCreateStrided(ceed, num_elem, 1, 1, num_elem,
                                                        CEED_STRIDES_BACKEND, &attr_restr));
  ceed::InitConstantLineBasis(ceed, 1, num_qpts, &attr_basis);
  CeedVector elem_attr_vec;
  ceed::InitCeedVector(elem_attr, ceed, &elem_attr_vec);

  // Allocate storage for geometry factor data (attribute + quadrature weight + Jacobian at
  // each quadrature point, optionally followed by the quadrature point coordinates for 3D
  // domain elements). The vector is only ever written and read by libCEED operators on this
  // Ceed context, so it is stored in the backend's own strided layout
  // (CEED_STRIDES_BACKEND, as for the assembled quadrature data). Backends whose E-vector
  // layout matches that layout (the GPU backends) then read the vector directly as the
  // E-vector of every operator instead of gathering a copy of it per operator at setup.
  coords = coords && data.dim == 3 && data.space_dim == 3;
  const CeedInt geom_data_size =
      ceed::CeedGeometryDataSize(data.space_dim, data.dim, coords);
  const CeedSize geom_data_length =
      static_cast<CeedSize>(num_elem) * num_qpts * geom_data_size;
  PalaceCeedCall(ceed, CeedVectorCreate(ceed, geom_data_length, &data.geom_data));
  PalaceCeedCall(ceed, CeedElemRestrictionCreateStrided(
                           ceed, num_elem, num_qpts, geom_data_size, geom_data_length,
                           CEED_STRIDES_BACKEND, &data.geom_data_restr));
  if (!data.active_indices.empty() && data.active_indices.size() < num_elem)
  {
    // Reuse the full geometry vector without copying any factors. Each offset addresses the
    // first component at one quadrature point of an active element in the full vector; the
    // component stride then selects the remaining components at that point. The vector
    // layout is the backend's, queried from the strided restriction (as [nodes, components,
    // elements] strides) rather than assumed.
    CeedInt layout[3];
    PalaceCeedCall(ceed, CeedElemRestrictionGetLLayout(data.geom_data_restr, layout));
    std::vector<CeedInt> active_offsets(data.active_indices.size() * num_qpts);
    for (std::size_t k = 0; k < data.active_indices.size(); k++)
    {
      const CeedInt elem_offset = data.active_indices[k] * layout[2];
      for (CeedInt q = 0; q < num_qpts; q++)
      {
        active_offsets[k * num_qpts + q] = elem_offset + q * layout[0];
      }
    }
    PalaceCeedCall(ceed, CeedElemRestrictionCreate(
                             ceed, data.active_indices.size(), num_qpts, geom_data_size,
                             layout[1], geom_data_length, CEED_MEM_HOST, CEED_COPY_VALUES,
                             active_offsets.data(), &data.active_geom_data_restr));
  }

  // Compute the required geometry factors at quadrature points.
  ceed::AssembleCeedGeometryData(ceed, mesh_restr, mesh_basis, mesh_nodes_vec, attr_restr,
                                 attr_basis, elem_attr_vec, data.geom_data,
                                 data.geom_data_restr, coords);

  // The geometry factors of affine simplices are the same at all points, so they are also
  // computed once per element (at the first point of a rule, with unit weight) for
  // operators with bases from ceed::InitReducedBasis. On curved meshes, the elements whose
  // geometry factors are the same at all points (to rounding) are affine. The geometry
  // data with coordinates (for the integrators restricted to given attributes) has no such
  // factors.
  const mfem::FiniteElement *mesh_fe =
      mesh_fespace.FEColl()->FiniteElementForGeometry(geom);
  if (!mesh_fe)
  {
    mesh_fe = mesh_fespace.FEColl()->TraceFiniteElementForGeometry(geom);
  }
  CeedMemType mem_type;
  PalaceCeedCall(ceed, CeedGetPreferredMemType(ceed, &mem_type));
  if (mem_type == CEED_MEM_HOST && !coords && mesh_fe && num_elem > 0 &&
      (geom == mfem::Geometry::SEGMENT || geom == mfem::Geometry::TRIANGLE ||
       geom == mfem::Geometry::TETRAHEDRON))
  {
    std::vector<int> affine;
    if (mesh_fe->GetOrder() == 1)
    {
      affine.resize(num_elem);
      std::iota(affine.begin(), affine.end(), 0);
    }
    else
    {
      affine = (data.dim == mesh.Dimension())
                   ? GetAffineElementPositions(mesh_nodes, geom, data.indices)
                   : std::vector<int>();
    }
    if (!affine.empty())
    {
      const mfem::IntegrationRule &ir = mfem::IntRules.Get(geom, 0);
      const mfem::DofToQuad &maps = mesh_fe->GetDofToQuad(ir, mfem::DofToQuad::FULL);
      const mfem::IntegrationPoint &ip = ir.IntPoint(0);
      const CeedScalar q_ref[3] = {ip.x, ip.y, ip.z}, q_weight = 1.0;
      CeedBasis affine_mesh_basis, affine_attr_basis;
      PalaceCeedCall(ceed, CeedBasisCreateH1(ceed, ceed::GetCeedTopology(geom),
                                             mesh_fespace.GetVDim(), maps.ndof, 1,
                                             maps.Bt.GetData(), maps.Gt.GetData(), q_ref,
                                             &q_weight, &affine_mesh_basis));
      ceed::InitConstantLineBasis(ceed, 1, 1, &affine_attr_basis);
      const CeedSize affine_length = static_cast<CeedSize>(num_elem) * geom_data_size;
      const CeedInt affine_strides[3] = {1, 1, geom_data_size};
      CeedVector affine_data;
      CeedElemRestriction affine_restr;
      PalaceCeedCall(ceed, CeedVectorCreate(ceed, affine_length, &affine_data));
      PalaceCeedCall(ceed, CeedElemRestrictionCreateStrided(ceed, num_elem, 1,
                                                            geom_data_size, affine_length,
                                                            affine_strides, &affine_restr));
      ceed::AssembleCeedGeometryData(ceed, mesh_restr, affine_mesh_basis, mesh_nodes_vec,
                                     attr_restr, affine_attr_basis, elem_attr_vec,
                                     affine_data, affine_restr);
      PalaceCeedCall(ceed, CeedElemRestrictionDestroy(&affine_restr));
      PalaceCeedCall(ceed, CeedBasisDestroy(&affine_mesh_basis));
      PalaceCeedCall(ceed, CeedBasisDestroy(&affine_attr_basis));
      if (affine.size() == num_elem)
      {
        data.affine_geom_data = affine_data;
      }
      else
      {
        std::vector<int> curved;
        curved.reserve(num_elem - affine.size());
        for (std::size_t i = 0, k = 0; i < num_elem; i++)
        {
          if (k < affine.size() && affine[k] == static_cast<int>(i))
          {
            k++;
          }
          else
          {
            curved.push_back(static_cast<int>(i));
          }
        }
        data.parts.push_back(
            GetGeometryDataPart(ceed, data, 1, std::move(affine), affine_data, num_qpts));
        data.parts.push_back(
            GetGeometryDataPart(ceed, data, 2, std::move(curved), nullptr, num_qpts));
        PalaceCeedCall(ceed, CeedVectorDestroy(&affine_data));
      }
    }
  }
  PalaceCeedCall(ceed, CeedVectorDestroy(&mesh_nodes_vec));
  PalaceCeedCall(ceed, CeedElemRestrictionDestroy(&mesh_restr));
  PalaceCeedCall(ceed, CeedBasisDestroy(&mesh_basis));
  PalaceCeedCall(ceed, CeedVectorDestroy(&elem_attr_vec));
  PalaceCeedCall(ceed, CeedElemRestrictionDestroy(&attr_restr));
  PalaceCeedCall(ceed, CeedBasisDestroy(&attr_basis));

  return data;
}

auto BuildCeedGeomFactorData(
    const mfem::ParMesh &mesh, const std::unordered_map<int, int> &loc_attr,
    const std::unordered_map<int, std::unordered_map<int, int>> &loc_bdr_attr,
    const std::vector<int> &active_attr, const std::vector<int> &active_bdr_attr, Ceed ceed,
    bool ceed_from_self, const std::vector<int> *attr_list = nullptr)
{
  // With attr_list, only the domain elements of the given (sorted) attributes, with the
  // quadrature point coordinates and without the shared element subsets.
  const bool coords = (attr_list != nullptr);
  const std::vector<int> no_active_attr;
  // Create a list of the element indices in the mesh corresponding to a given thread and
  // element geometry type and corresponding geometry factor data. libCEED operators will be
  // constructed in parallel over threads, where each thread builds a composite operator
  // with sub-operators for each geometry.
  const std::size_t nt = ceed::internal::NumCeeds();
  auto it = std::find(ceed::internal::GetCeedObjects().begin(),
                      ceed::internal::GetCeedObjects().end(), ceed);
  MFEM_VERIFY(it != ceed::internal::GetCeedObjects().end(),
              "Unable to find matching Ceed context in BuildCeedGeomFactorData!");
  std::size_t i = std::distance(ceed::internal::GetCeedObjects().begin(), it);
  mfem::FaceElementTransformations FET;
  mfem::IsoparametricTransformation T1, T2;
  ceed::GeometryObjectMap<ceed::CeedGeomFactorData> geom_data_map;

  // First domain elements.
  {
    const int num_elem = mesh.GetNE();
    const int stride = (num_elem + nt - 1) / nt;
    const int start = i * stride;
    const int stop = std::min(start + stride, num_elem);
    constexpr bool use_bdr = false;
    auto GetCeedAttribute = GetCeedDomainAttributeMap(mesh, loc_attr, loc_bdr_attr,
                                                      ceed_from_self, FET, T1, T2);
    auto element_indices = GetElementIndices(mesh, use_bdr, start, stop);
    for (auto &[geom, indices] : element_indices)
    {
      if (attr_list)
      {
        std::erase_if(
            indices, [&](int e)
            { return !std::ranges::binary_search(*attr_list, mesh.GetAttribute(e)); });
        if (indices.empty())
        {
          continue;
        }
      }
      // The shared active-domain subset does not apply to the geometry factor data
      // restricted to given attributes.
      auto [active_indices, elem_attr] = GetElementAttributes(
          indices, GetCeedAttribute, attr_list ? no_active_attr : active_attr);
      geom_data_map.emplace(geom,
                            AssembleGeometryData(ceed, geom, indices, active_indices,
                                                 *mesh.GetNodes(), elem_attr, coords));
    }
  }

  // Then boundary elements. For embedded meshes (dim != sdim), boundary element geometry
  // data is only available when the CEED data has been rebuilt from the mesh itself
  // (after attribute remapping on a boundary submesh).
  if (!attr_list && (mesh.Dimension() == mesh.SpaceDimension() || ceed_from_self))
  {
    const int nbe = mesh.GetNBE();
    const int stride = (nbe + nt - 1) / nt;
    const int start = i * stride;
    const int stop = std::min(start + stride, nbe);
    constexpr bool use_bdr = true;
    auto GetCeedAttribute = GetCeedBdrAttributeMap(mesh, loc_bdr_attr, FET, T1, T2);
    auto element_indices = GetElementIndices(mesh, use_bdr, start, stop);
    for (auto &[geom, indices] : element_indices)
    {
      auto [active_indices, elem_attr] =
          GetElementAttributes(indices, GetCeedAttribute, active_bdr_attr);
      geom_data_map.emplace(geom, AssembleGeometryData(ceed, geom, indices, active_indices,
                                                       *mesh.GetNodes(), elem_attr, false));
    }
  }

  return geom_data_map;
}

}  // namespace

const ceed::GeometryObjectMap<ceed::CeedGeomFactorData> &
Mesh::GetCeedGeomFactorData(Ceed ceed) const
{
  auto it = geom_data.find(ceed);
  MFEM_ASSERT(it != geom_data.end(), "Unknown Ceed context in GetCeedGeomFactorData!");
  auto &geom_data_map = it->second;
  if (geom_data_map.empty() && !loc_attr.empty())
  {
    geom_data_map = BuildCeedGeomFactorData(*mesh, loc_attr, loc_bdr_attr, active_attr,
                                            active_bdr_attr, ceed, ceed_from_self);
  }
  return geom_data_map;
}

const ceed::CeedGeomFactorData *
Mesh::GetCeedAffineGeomFactorData(Ceed ceed, mfem::Geometry::Type geom,
                                  const ceed::CeedGeomFactorData &data, int num_qpts) const
{
  if (!data.affine_geom_data)
  {
    return nullptr;
  }
  auto map_it = affine_geom_data.find(ceed);
  MFEM_ASSERT(map_it != affine_geom_data.end(),
              "Unknown Ceed context in GetCeedAffineGeomFactorData!");
  auto &affine_map = map_it->second;
  const auto key = std::make_tuple(geom, data.part, num_qpts);
  auto affine_it = affine_map.find(key);
  if (affine_it != affine_map.end())
  {
    return &affine_it->second;
  }

  // Every point of an element reads the element's geometry factors (the vector has those
  // of all elements of the full list).
  ceed::CeedGeomFactorData affine;
  affine.dim = data.dim;
  affine.space_dim = data.space_dim;
  affine.part = data.part;
  affine.indices = data.indices;
  affine.active_indices = data.active_indices;
  affine.geom_data = nullptr;
  PalaceCeedCall(ceed, CeedVectorReferenceCopy(data.affine_geom_data, &affine.geom_data));
  const CeedInt geom_data_size = 2 + data.space_dim * data.dim;
  CeedSize length;
  PalaceCeedCall(ceed, CeedVectorGetLength(data.affine_geom_data, &length));
  auto CreateRestriction = [&](const std::vector<int> *elements, std::size_t num_elem,
                               CeedElemRestriction *restr)
  {
    std::vector<CeedInt> offsets(num_elem * num_qpts);
    for (std::size_t k = 0; k < num_elem; k++)
    {
      const int i = elements ? (*elements)[k] : static_cast<int>(k);
      const CeedInt offset = (data.part ? data.positions[i] : i) * geom_data_size;
      for (int q = 0; q < num_qpts; q++)
      {
        offsets[k * num_qpts + q] = offset;
      }
    }
    PalaceCeedCall(ceed, CeedElemRestrictionCreate(
                             ceed, num_elem, num_qpts, geom_data_size, 1, length,
                             CEED_MEM_HOST, CEED_COPY_VALUES, offsets.data(), restr));
  };
  CreateRestriction(nullptr, data.indices.size(), &affine.geom_data_restr);
  if (!data.active_indices.empty() && data.active_indices.size() < data.indices.size())
  {
    CreateRestriction(&data.active_indices, data.active_indices.size(),
                      &affine.active_geom_data_restr);
  }
  return &affine_map.emplace(key, std::move(affine)).first->second;
}

void Mesh::SetCeedActiveAttributes(std::vector<int> active_attr_,
                                   std::vector<int> active_bdr_attr_)
{
  auto Normalize = [](std::vector<int> &attr, std::size_t max_attr)
  {
    std::sort(attr.begin(), attr.end());
    attr.erase(std::unique(attr.begin(), attr.end()), attr.end());
    MFEM_VERIFY(attr.empty() || (attr.front() > 0 && attr.back() <= max_attr),
                "Invalid process-local libCEED element-set attribute!");
  };
  Normalize(active_attr_, MaxCeedAttribute());
  Normalize(active_bdr_attr_, MaxCeedBdrAttribute());
  if (active_attr_ == active_attr && active_bdr_attr_ == active_bdr_attr)
  {
    // Reconfiguring with the same sets is a no-op. This happens for the mesh levels
    // retained across adaptive refinement iterations, whose geometry data stays valid.
    return;
  }
  // The element subsets are baked into the geometry data and into the finite element
  // restrictions built from it, so the sets can only change before any geometry data exists
  // (the sets depend only on the configuration, so this never happens within a run).
  for (const auto &[ceed, geom_data_map] : geom_data)
  {
    MFEM_VERIFY(geom_data_map.empty(),
                "Cannot change the libCEED element sets after geometry data is built!");
  }
  active_attr = std::move(active_attr_);
  active_bdr_attr = std::move(active_bdr_attr_);
}

const ceed::GeometryObjectMap<ceed::CeedGeomFactorData> &
Mesh::GetCeedGeomFactorData(Ceed ceed, const std::vector<int> &attr_list) const
{
  MFEM_ASSERT(std::ranges::is_sorted(attr_list),
              "Attribute list for the geometry factor data must be sorted!");
  // The map entries are inserted by each thread for its own Ceed context.
  std::optional<ceed::GeometryObjectMap<ceed::CeedGeomFactorData>> *geom_data_map;
  PalacePragmaOmp(critical(GetCeedGeomFactorData))
  {
    geom_data_map = &geom_data_attr[attr_list][ceed];
  }
  if (!geom_data_map->has_value())
  {
    *geom_data_map =
        BuildCeedGeomFactorData(*mesh, loc_attr, loc_bdr_attr, active_attr, active_bdr_attr,
                                ceed, ceed_from_self, &attr_list);
  }
  return **geom_data_map;
}

void Mesh::ResetCeedObjects()
{
  for (auto &[ceed, geom_data_map] : geom_data)
  {
    for (auto &[key, val] : geom_data_map)
    {
      DestroyGeometryData(ceed, val);
    }
  }
  for (auto &[ceed, affine_map] : affine_geom_data)
  {
    for (auto &[key, val] : affine_map)
    {
      DestroyGeometryData(ceed, val);
    }
  }
  geom_data.clear();
  affine_geom_data.clear();
  for (auto &[attr_list, ceed_map] : geom_data_attr)
  {
    for (auto &[ceed, geom_data_map] : ceed_map)
    {
      if (geom_data_map)
      {
        for (auto &[key, val] : *geom_data_map)
        {
          DestroyGeometryData(ceed, val);
        }
      }
    }
  }
  geom_data_attr.clear();
  for (std::size_t i = 0; i < ceed::internal::GetCeedObjects().size(); i++)
  {
    Ceed ceed = ceed::internal::GetCeedObjects()[i];
    geom_data.emplace(ceed, ceed::GeometryObjectMap<ceed::CeedGeomFactorData>());
    affine_geom_data.emplace(
        ceed,
        std::map<std::tuple<mfem::Geometry::Type, int, int>, ceed::CeedGeomFactorData>());
  }
}

void Mesh::Update()
{
  // Attribute mappings, etc. are always constructed for the parent mesh (use boundary
  // attribute maps for the domain attributes of a boundary submesh, for example).
  ceed_from_self = false;
  auto &parent_mesh = GetParentMesh(*mesh);
  parent_mesh.ExchangeFaceNbrData();
  loc_attr.clear();
  loc_bdr_attr.clear();
  loc_attr = BuildCeedAttributes(parent_mesh);
  loc_bdr_attr = BuildCeedBdrAttributes(parent_mesh);
  active_attr.clear();
  active_bdr_attr.clear();
  ResetCeedObjects();
}

const CrackSides &Mesh::GetCrackSides(const std::vector<int> &attr_list) const
{
  std::vector<int> key(attr_list);
  std::sort(key.begin(), key.end());
  key.erase(std::unique(key.begin(), key.end()), key.end());
  auto &entry = crack_sides[key];
  if (entry.mesh == mesh.get() && entry.sequence == mesh->GetSequence())
  {
    return entry.sides;
  }
  const int bdr_attr_max = mesh->bdr_attributes.Size() ? mesh->bdr_attributes.Max() : 0;
  mfem::Array<int> marker(bdr_attr_max);
  marker = 0;
  for (auto attr : key)
  {
    if (attr > 0 && attr <= bdr_attr_max)
    {
      marker[attr - 1] = 1;
    }
  }
  if (!mesh::HasHangingEntities(*mesh))
  {
    entry.sides = mesh::ComputeCrackSides(*mesh, marker);
  }
  else
  {
    // The sides of the root elements of the mesh are computed once, and the sides of the
    // elements of the mesh are inherited from them through any refinement and rebalancing.
    if (entry.root_mesh != mesh.get())
    {
      entry.root_valid = mesh::ComputeRootCrackSides(*mesh, marker, entry.root_sides);
      entry.root_mesh = mesh.get();
      if (!entry.root_valid)
      {
        // For example a nonconforming mesh created from the elements of another one, whose
        // refinement hierarchy is lost.
        Mpi::Warning(mesh->GetComm(),
                     "The sides of the interior boundaries cannot be identified on this "
                     "nonconforming mesh, whose interior boundaries are not faces of the "
                     "elements of the coarsest mesh of its refinement hierarchy, or whose "
                     "coarsest mesh is nonconforming: error estimation will assume "
                     "continuous fluxes across interior boundaries for the whole "
                     "simulation, which overestimates the error next to them!\n");
      }
    }
    if (entry.root_valid)
    {
      entry.sides = mesh::InheritRootCrackSides(*mesh, entry.root_sides);
    }
    else
    {
      entry.sides.Reset(mesh->GetNE());
    }
  }
  entry.mesh = mesh.get();
  entry.sequence = mesh->GetSequence();
  return entry.sides;
}

void Mesh::InheritCrackSides(const std::vector<int> &attr_list,
                             const Mesh &coarse_mesh) const
{
  // The parents of the coarse-to-fine transformations are checked against the number of
  // coarse elements by mesh::InheritCrackSides.
  MFEM_VERIFY(mesh->GetLastOperation() == mfem::Mesh::REFINE,
              "Interior boundary sides can only be inherited from the mesh this mesh was "
              "refined from!");
  const auto &coarse_sides = coarse_mesh.GetCrackSides(attr_list);
  std::vector<int> key(attr_list);
  std::sort(key.begin(), key.end());
  key.erase(std::unique(key.begin(), key.end()), key.end());
  auto &entry = crack_sides[key];
  entry.sides =
      mesh::InheritCrackSides(*mesh, mesh->GetRefinementTransforms(), coarse_sides);
  entry.mesh = mesh.get();
  entry.sequence = mesh->GetSequence();
}

void Mesh::RebuildCeedAttributes()
{
  // Rebuild CEED attribute maps from the mesh's own elements (not the parent). This is
  // needed after remapping attributes on a boundary submesh. For ranks with no local
  // elements (e.g., wave port submesh on ranks without port elements), the maps are left
  // empty. Sets the ceed_from_self flag so that BuildCeedGeomFactorData uses loc_attr for
  // domain elements (instead of the ParSubMesh-specific loc_bdr_attr path) and builds
  // boundary element geometry data (even when dim != sdim).
  loc_attr.clear();
  loc_bdr_attr.clear();
  mesh->ExchangeFaceNbrData();  // MPI collective — all ranks must participate
  if (mesh->GetNE() > 0)
  {
    loc_attr = BuildCeedAttributes(*mesh);
    loc_bdr_attr = BuildCeedBdrAttributes(*mesh);
  }
  ceed_from_self = true;
  active_attr.clear();
  active_bdr_attr.clear();
  ResetCeedObjects();
}

}  // namespace palace
