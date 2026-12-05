// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2mesh.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstring>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>
#include <fmt/format.h>
#include <nlohmann/json.hpp>
#include "utils/communication.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"
#include "utils/memoryreporting.hpp"
#include "utils/metaledge.hpp"
#include "utils/npyarray.hpp"
#include "utils/outputfile.hpp"

namespace palace::identv2
{

using json = nlohmann::json;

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

// The coordinate quantum q = 10^(floor(log10 vmax) - d + 1) of the file's digits d and its
// largest coordinate vmax (SPEC S1.10 (1)); 0 without either.
double CoordinateQuantum(int digits, double max_abs)
{
  return (digits > 0 && max_abs > 0.0)
             ? std::pow(10.0, std::floor(std::log10(max_abs)) - digits + 1)
             : 0.0;
}

// One array of the dump as a .npy file: the values' bytes as they are (a little-endian
// host).
template <typename T>
std::string NpyFile(const char *descr, std::vector<std::size_t> shape,
                    const std::vector<T> &values)
{
  npy::NpyArray array{descr, false, std::move(shape),
                      std::string(values.size() * sizeof(T), '\0')};
  if (!values.empty())
  {
    std::memcpy(array.data.data(), values.data(), array.data.size());
  }
  return npy::FormatNpy(array);
}

// The dump's arrays as .npy files by name (design note 7; EdgeStageDump gives the shapes).
void AddDumpArrays(const EdgeStageDump &d, std::map<std::string, std::string> &files)
{
  const std::size_t n = d.chain_loop.size(), N = d.raw_fixed.size(),
                    M = d.piece_class.size(), E = d.edge_class.size(),
                    U = d.undecided_edge.size();
  files["chain_offsets.npy"] = NpyFile("<i8", {n + 1}, d.chain_offsets);
  files["chain_loop.npy"] = NpyFile("|b1", {n}, d.chain_loop);
  files["chain_ends.npy"] = NpyFile("<i1", {n, 2}, d.chain_ends);
  files["raw_xyz.npy"] = NpyFile("<f8", {N, 3}, d.raw_xyz);
  files["raw_fixed.npy"] = NpyFile("|b1", {N}, d.raw_fixed);
  files["raw_nearband.npy"] = NpyFile("|b1", {N}, d.raw_nearband);
  files["kept_offsets.npy"] = NpyFile("<i8", {n + 1}, d.kept_offsets);
  files["kept.npy"] = NpyFile("<i8", {d.kept.size()}, d.kept);
  files["loop_start.npy"] = NpyFile("<i8", {n}, d.loop_start);
  files["start_rule.npy"] = NpyFile("<i1", {n}, d.start_rule);
  files["piece_class.npy"] = NpyFile("<i1", {M}, d.piece_class);
  files["piece_conductor.npy"] = NpyFile("<i4", {M}, d.piece_conductor);
  files["piece_nmetal.npy"] = NpyFile("<f8", {M, 3}, d.piece_nmetal);
  files["edge_nodes.npy"] = NpyFile("<i8", {E, 2}, d.edge_nodes);
  files["node_xyz.npy"] = NpyFile("<f8", {d.node_xyz.size() / 3, 3}, d.node_xyz);
  files["edge_class.npy"] = NpyFile("<i1", {E}, d.edge_class);
  files["edge_m.npy"] = NpyFile("<i1", {E}, d.edge_m);
  files["edge_conductor.npy"] = NpyFile("<i4", {E}, d.edge_conductor);
  files["undecided_edge.npy"] = NpyFile("<i8", {U}, d.undecided_edge);
  files["undecided_mid.npy"] = NpyFile("<f8", {U, 3}, d.undecided_mid);
  files["undecided_dir.npy"] = NpyFile("<f8", {U, 3}, d.undecided_dir);
  files["undecided_ends.npy"] =
      NpyFile("<i8", {d.undecided_ends.size() / 3, 3}, d.undecided_ends);
}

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
    // A two-sided boundary triangle is wound as its face, out of element[0] (side[0]), as
    // an untagged face is (ruling P3B-R45): an odd orientation reflects the face.
    const auto side = sides(face);
    int bdr_face, orientation;
    mesh.GetBdrElementFace(be, &bdr_face, &orientation);
    if (side[1] >= 0 && orientation % 2 == 1)
    {
      std::swap(vertices[1], vertices[2]);
    }
    Append(vertices, attribute, kind, side);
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
  // P1-R15: a periodic mesh (discontinuous nodes) is refused before anything reads its
  // vertices, on every process after the global OR.
  const mfem::GridFunction *nodes = mesh.GetNodes();
  bool discontinuous_nodes = nodes && nodes->FESpace()->FEColl()->GetContType() ==
                                          mfem::FiniteElementCollection::DISCONTINUOUS;
  Mpi::GlobalOr(1, &discontinuous_nodes, comm);
  StopOnPeriodicMesh(discontinuous_nodes);
  EdgeStageResult result;
  result.root_memory_before = root ? memory_reporting::GetCurrentMemory() : 0;
  result.root_high_water_before = root ? memory_reporting::GetPeakMemory() : 0;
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
    BoundaryTriangles &gathered = result.gathered;
    gathered.xyz = std::move(xyz);
    for (std::size_t t = 0; 4 * t < ints.size(); t++)
    {
      gathered.attribute.push_back(ints[4 * t]);
      gathered.kind.push_back(static_cast<std::uint8_t>(ints[4 * t + 1]));
      gathered.material.insert(gathered.material.end(), {ints[4 * t + 2], ints[4 * t + 3]});
    }
    result.classification = ClassifyBoundaryTriangles(gathered, result.X, R);
    result.chains = BuildChains(result.classification, result.X, R);
    result.root_high_water_after = memory_reporting::GetPeakMemory();
  }
  std::int64_t metal_side_nodes = result.chains.metal_side_nodes;
  Mpi::Broadcast(1, &metal_side_nodes, 0, comm);
  StopOnMetalSideNodes(metal_side_nodes);
  return result;
}

std::string CoordinateQuantumLine(int digits, double max_abs, double tolerance)
{
  const double q = CoordinateQuantum(digits, max_abs);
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

void StopOnPeriodicMesh(bool discontinuous_nodes)
{
  MFEM_VERIFY(
      !discontinuous_nodes,
      "IDENTIFICATION v2 REFUSED (ruling P1-R15): the mesh is periodic (its nodes are "
      "a discontinuous space); identification v2 reads the corner positions of the "
      "boundary faces, which a periodic mesh identifies across its periodic faces. "
      "The identification of record serves this mesh: turn the developer switch of "
      "identification v2 off.");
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

std::map<std::string, std::string> EdgeStageDumpFiles(const EdgeStageResult &stage,
                                                      double length_scale, int ranks,
                                                      double seconds)
{
  MFEM_VERIFY(std::endian::native == std::endian::little,
              "IDENTIFICATION v2: the dump is written on a little-endian host only!");
  const EdgeClassification &c = stage.classification;
  const ChainSet &ch = stage.chains;
  std::map<std::string, std::string> files;
  AddDumpArrays(DumpArrays(c, ch), files);
  const PerimeterLengths p = EdgeLengths(c);
  const double k = length_scale, tol = FilterTolerance(stage.X, stage.R);
  json perimeter;
  perimeter["Lengths"] = {{"S", k * p.s},
                          {"P", k * p.p},
                          {"C", k * p.c},
                          {"W", k * p.w},
                          {"UNDECIDED", k * p.undecided},
                          {"Gamma", k * p.gamma},
                          {"MetalEdges", k * p.metal},
                          {"Unclassified", k * p.unclassified},
                          {"DIEL", k * p.diel},
                          {"DIEL-UNDECIDED", k * p.diel_undecided}};
  perimeter["LengthUnit"] = "mesh";
  // The nondimensional positions of the arrays x this = the mesh file's units.
  perimeter["MeshLengthRelativeScale"] = k;
  perimeter["Triangles"] = {{"Merged", c.merged},
                            {"MergedOfDifferentAttributes", c.merged_different_attribute},
                            {"EdgesOfDifferentAttributes", c.edge_attribute_differs}};
  perimeter["Chains"] = {{"Chains", ch.chains.size()},
                         {"Loops", ch.loops},
                         {"EndEnds", ch.end_ends},
                         {"JunctionEnds", ch.junction_ends},
                         {"RawNodes", ch.raw_nodes},
                         {"KeptNodes", ch.kept_nodes},
                         {"MetalSideNodes", ch.metal_side_nodes}};
  perimeter["Nondimensional"] = {{"X", stage.X}, {"R", stage.R}, {"Tolerance", tol}};
  files["perimeter.json"] = perimeter.dump(2) + "\n";
  const double q = CoordinateQuantum(stage.file_digits, stage.file_max_abs);
  const json lines = {{"CoordinateDigits", stage.file_digits},
                      {"MaxAbsCoordinate", stage.file_max_abs},
                      {"CoordinateQuantum", q},
                      {"FilterTolerance", tol * length_scale},
                      {"QuantumAboveTolerance", q > tol * length_scale},
                      {"NearToleranceNodes", ch.nearband_nodes},
                      {"NearToleranceChains", ch.nearband_chains}};
  files["lines.json"] = lines.dump(2) + "\n";
  const json run = {{"Ranks", ranks},
                    {"TrianglesGathered", stage.triangles},
                    {"GatheredBytes", stage.gathered_bytes},
                    {"DegenerateDropped", c.degenerate_dropped},
                    {"UntaggedDropped", c.untagged_dropped},
                    {"QuadrilateralOther", stage.quadrilateral_other},
                    {"RootMemoryBefore", stage.root_memory_before},
                    {"RootProcessHighWaterMarkBefore", stage.root_high_water_before},
                    {"RootProcessHighWaterMarkAfter", stage.root_high_water_after},
                    {"Seconds", seconds}};
  files["stage.json"] = run.dump(2) + "\n";
  return files;
}

void WriteEdgeStageDump(const fs::path &dir,
                        const std::map<std::string, std::string> &files)
{
  for (const auto &[name, bytes] : files)
  {
    WriteOutputFile(dir / name,
                    [&](std::ostream &out) { out.write(bytes.data(), bytes.size()); });
  }
}

}  // namespace palace::identv2
