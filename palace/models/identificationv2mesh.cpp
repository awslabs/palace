// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2mesh.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <string>
#include <vector>
#include <fmt/format.h>
#include "utils/communication.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"
#include "utils/memoryreporting.hpp"
#include "utils/metaledge.hpp"

namespace palace::identv2
{

namespace
{

// The Domains.Materials entry of each domain attribute (as the reference maps a
// tetrahedron's attribute to its material entry); an attribute no entry names maps to -1.
int MaterialIndex(const std::map<int, int> &material_index, int attribute)
{
  const auto it = material_index.find(attribute);
  return (it == material_index.end()) ? -1 : it->second;
}

std::map<int, int> MaterialIndexByAttribute(const IoData &iodata)
{
  std::map<int, int> material_index;
  const auto &materials = iodata.domains.materials;
  for (std::size_t i = 0; i < materials.size(); i++)
  {
    for (const int attribute : materials[i].attributes)
    {
      material_index.emplace(attribute, static_cast<int>(i));
    }
  }
  return material_index;
}

// The boundary attributes of lumped ports (every element) and wave ports.
std::set<int> PortAttributes(const IoData &iodata)
{
  std::set<int> ports;
  for (const auto &[index, port] : iodata.boundaries.lumpedport)
  {
    (void)index;
    for (const auto &element : port.elements)
    {
      ports.insert(element.attributes.begin(), element.attributes.end());
    }
  }
  for (const auto &[index, port] : iodata.boundaries.waveport)
  {
    (void)index;
    ports.insert(port.attributes.begin(), port.attributes.end());
  }
  return ports;
}

// The domain attributes of the two elements beside a face, read as the metal-edge
// extraction reads them (utils/metaledge.cpp): a neighbour on another rank through its
// exchanged element attribute. Constructing it is collective.
class FaceSideAttributes
{
public:
  explicit FaceSideAttributes(const mfem::ParMesh &mesh)
    : mesh(mesh), fec(0, mesh.Dimension()),
      fespace(&const_cast<mfem::ParMesh &>(mesh), &fec), attribute(&fespace)
  {
    const_cast<mfem::ParMesh &>(mesh).ExchangeFaceNbrData();
    mfem::Array<int> dofs;
    for (int element = 0; element < mesh.GetNE(); element++)
    {
      fespace.GetElementDofs(element, dofs);
      attribute[dofs[0]] = mesh.GetAttribute(element);
    }
    attribute.ExchangeFaceNbrData();
  }

  // The two attributes beside face `face`, the second -1 when this rank's view has no
  // second element (a boundary face, or the coarse side of a nonconforming face).
  std::array<int, 2> operator()(int face) const
  {
    const auto info = mesh.GetFaceInformation(face);
    std::array<int, 2> side = {mesh.GetAttribute(info.element[0].index), -1};
    if (info.element[1].location == mfem::Mesh::ElementLocation::Local)
    {
      side[1] = mesh.GetAttribute(info.element[1].index);
    }
    else if (info.element[1].location == mfem::Mesh::ElementLocation::FaceNbr)
    {
      mfem::Array<int> dofs;
      fespace.GetFaceNbrElementVDofs(info.element[1].index, dofs);
      side[1] = static_cast<int>(std::llround(attribute.FaceNbrData()[dofs[0]]));
    }
    return side;
  }

private:
  const mfem::ParMesh &mesh;
  mfem::L2_FECollection fec;
  mfem::ParFiniteElementSpace fespace;
  mfem::ParGridFunction attribute;
};

}  // namespace

LocalTrianglePack PackLocalTriangles(const IoData &iodata, const mfem::ParMesh &mesh)
{
  const FaceSideAttributes sides(mesh);
  const auto material_index = MaterialIndexByAttribute(iodata);
  const auto metal = MetalBoundaryConditionsByAttribute(iodata.boundaries);
  const auto ports = PortAttributes(iodata);
  // Faces Palace cracked are one-sided now but no truncation: the reference reads the
  // uncracked file (design note 1.1, the review's MINOR-3).
  const auto &cracked = iodata.boundaries.cracked_attributes;
  LocalTrianglePack pack;
  auto &out = pack.triangles;
  auto Append = [&](const mfem::Array<int> &vertices, int attribute, std::uint8_t kind,
                    const std::array<int, 2> &side)
  {
    for (int i = 0; i < 3; i++)
    {
      const auto x = mesh::GetVertexCoordinates(mesh, vertices[i]);
      out.xyz.insert(out.xyz.end(), x.begin(), x.end());
    }
    out.attribute.push_back(attribute);
    out.kind.push_back(kind);
    for (const int a : side)
    {
      out.material.push_back((a < 0) ? -1 : MaterialIndex(material_index, a));
    }
  };
  std::vector<bool> has_boundary_element(mesh.GetNumFaces(), false);
  mfem::Array<int> vertices;
  for (int be = 0; be < mesh.GetNBE(); be++)
  {
    const int attribute = mesh.GetBdrAttribute(be);
    const int face = mesh.GetBdrElementFaceIndex(be);
    has_boundary_element[face] = true;
    const bool truncation =
        mesh.GetFaceInformation(face).IsBoundary() && !cracked.contains(attribute);
    const std::uint8_t kind = (metal.contains(attribute) ? kKindMetal : 0) |
                              (truncation ? kKindTruncation : 0) |
                              (ports.contains(attribute) ? kKindPort : 0);
    mesh.GetBdrElementVertices(be, vertices);
    if (vertices.Size() != 3)
    {
      (kind ? pack.quadrilateral_boundary : pack.quadrilateral_other)++;
      continue;
    }
    Append(vertices, attribute, kind, sides(face));
  }
  // Untagged faces: between elements of two different materials, holding no local boundary
  // element. A face shared with another rank, whose boundary element that rank holds, is
  // sent here too: the root drops it against the gathered boundary triangles.
  for (int face = 0; face < mesh.GetNumFaces(); face++)
  {
    if (has_boundary_element[face] || mesh.GetFaceInformation(face).element[1].location ==
                                          mfem::Mesh::ElementLocation::NA)
    {
      continue;
    }
    const auto side = sides(face);
    if (MaterialIndex(material_index, side[0]) == MaterialIndex(material_index, side[1]))
    {
      continue;
    }
    mesh.GetFaceVertices(face, vertices);
    if (vertices.Size() != 3)
    {
      pack.quadrilateral_other++;
      continue;
    }
    Append(vertices, 0, kKindUntagged, side);
  }
  return pack;
}

double GlobalCoordinateExtent(const mfem::ParMesh &mesh)
{
  double X = 0.0;
  for (int v = 0; v < mesh.GetNV(); v++)
  {
    for (const double c : mesh::GetVertexCoordinates(mesh, v))
    {
      X = std::max(X, std::abs(c));
    }
  }
  if (const mfem::GridFunction *nodes = mesh.GetNodes())
  {
    for (int i = 0; i < nodes->Size(); i++)
    {
      X = std::max(X, std::abs((*nodes)(i)));
    }
  }
  Mpi::GlobalMax(1, &X, mesh.GetComm());
  return X;
}

EdgeStageResult RunEdgeStage(const IoData &iodata, const mfem::ParMesh &mesh, double R)
{
  MPI_Comm comm = mesh.GetComm();
  const bool root = Mpi::Root(comm);
  EdgeStageResult result;
  result.root_memory_before = root ? memory_reporting::GetCurrentMemory() : 0;
  result.X = GlobalCoordinateExtent(mesh);
  result.file_digits = iodata.mesh_file_digits;
  result.file_max_abs = iodata.mesh_file_max_abs;
  Mpi::GlobalMax(1, &result.file_digits, comm);
  Mpi::GlobalMax(1, &result.file_max_abs, comm);
  double crack_displacement = iodata.crack_displacement;
  Mpi::GlobalMax(1, &crack_displacement, comm);
  StopOnCrackDisplacement(crack_displacement / iodata.units.GetMeshLengthRelativeScale(),
                          FilterTolerance(result.X, R));
  result.R = R;
  LocalTrianglePack pack = PackLocalTriangles(iodata, mesh);
  // Per triangle 9 doubles and 4 ints (attribute, kind, two materials): 88 B.
  std::vector<int> local_ints;
  local_ints.reserve(4 * pack.triangles.attribute.size());
  for (std::size_t t = 0; t < pack.triangles.attribute.size(); t++)
  {
    local_ints.insert(local_ints.end(),
                      {pack.triangles.attribute[t], int(pack.triangles.kind[t]),
                       pack.triangles.material[2 * t], pack.triangles.material[2 * t + 1]});
  }
  Mpi::LargeGatherPlan xyz_plan, int_plan;
  std::vector<double> xyz = Mpi::GatherLarge(pack.triangles.xyz, 0, comm, &xyz_plan);
  const std::vector<int> ints = Mpi::GatherLarge(local_ints, 0, comm, &int_plan);
  pack.triangles = {};
  local_ints = {};
  std::int64_t quadrilaterals[2] = {pack.quadrilateral_boundary, pack.quadrilateral_other};
  Mpi::GlobalSum(2, quadrilaterals, comm);
  result.quadrilateral_boundary = quadrilaterals[0];
  result.quadrilateral_other = quadrilaterals[1];
  StopOnQuadrilateralFaces(result.quadrilateral_boundary);
  result.triangles = int_plan.total / 4;
  result.gathered_bytes = xyz_plan.total * std::int64_t(sizeof(double)) +
                          int_plan.total * std::int64_t(sizeof(int));
  if (root)
  {
    BoundaryTriangles gathered;
    gathered.xyz = std::move(xyz);
    for (std::size_t t = 0; 4 * t < ints.size(); t++)
    {
      gathered.attribute.push_back(ints[4 * t]);
      gathered.kind.push_back(static_cast<std::uint8_t>(ints[4 * t + 1]));
      gathered.material.insert(gathered.material.end(), {ints[4 * t + 2], ints[4 * t + 3]});
    }
    result.classification = ClassifyBoundaryTriangles(gathered, result.X, R);
    result.chains = BuildChains(result.classification, result.X, R);
    result.root_peak_memory = memory_reporting::GetPeakMemory();
  }
  std::int64_t metal_side_nodes = result.chains.metal_side_nodes;
  Mpi::Broadcast(1, &metal_side_nodes, 0, comm);
  StopOnMetalSideNodes(metal_side_nodes);
  return result;
}

std::string CoordinateQuantumLine(int digits, double max_abs, double tolerance)
{
  const double q = (digits > 0 && max_abs > 0.0)
                       ? std::pow(10.0, std::floor(std::log10(max_abs)) - digits + 1)
                       : 0.0;
  if (q > tolerance)
  {
    return fmt::format("IDENTIFICATION v2: re-mesh reproducibility not guaranteed for this "
                       "file (coordinate quantum {:.3e} > filter tolerance {:.3e}, mesh "
                       "units)\n",
                       q, tolerance);
  }
  return fmt::format("IDENTIFICATION v2: coordinate quantum {:.3e} <= filter tolerance "
                     "{:.3e} (mesh units)\n",
                     q, tolerance);
}

void StopOnQuadrilateralFaces(std::int64_t faces)
{
  MFEM_VERIFY(faces == 0,
              "IDENTIFICATION v2 REFUSED (ruling P1-R7): the mesh holds "
                  << faces
                  << " quadrilateral metal, port or truncation faces; identification v2 "
                     "reads triangles only. The identification of record serves this mesh: "
                     "turn the developer switch of identification v2 off.");
}

void StopOnCrackDisplacement(double displacement, double tolerance)
{
  MFEM_VERIFY(!(displacement >= 0.25 * tolerance),
              "IDENTIFICATION v2 STOP (ruling P1-R8): the crack displacement bound "
              "CrackDisplacementFactor x h_min / order = "
                  << displacement << " reaches a quarter of the subdivision's tolerance "
                  << tolerance
                  << " (nondimensional): the two faces of a cracked sheet would not weld. "
                     "Lower Model.CrackDisplacementFactor.");
}

void StopOnMetalSideNodes(std::int64_t nodes)
{
  MFEM_VERIFY(
      nodes == 0,
      "IDENTIFICATION v2 STOP (ruling P1-R1): "
          << nodes
          << " raw chain nodes that the exact filter removes lie between two pieces "
             "whose metal sides differ by more than 60 degrees; version 2 does not "
             "choose a side there.");
}

}  // namespace palace::identv2
