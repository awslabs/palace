// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_FEM_SUBSTRUCTURE_MESH_HPP
#define PALACE_FEM_SUBSTRUCTURE_MESH_HPP

#include <array>
#include <memory>
#include <optional>
#include <string>
#include <vector>
#include <mfem.hpp>

namespace palace
{

class IoData;

// The meshes an offline substructuring run writes next to a saved model: the mesh of the
// region alone, <model>_region.mesh, and the interface Γ, <model>_interface.msh.
std::string RegionMeshPath(const std::string &model_path);
std::string InterfaceMeshPath(const std::string &model_path);

// The format version of the interface file (see WriteRegionMesh).
inline constexpr int kInterfaceMeshVersion = 1;

// What a model holds of its mesh of the region, for online runs on a mesh of the region
// alone (see AddRegionCollar), on rank 0: Γ, as the text of the interface file, and the
// collar, the environment elements that the mesh of the region lacks (see SplitRegionMesh).
// written is the same on every rank.
struct RegionMeshRecords
{
  std::string interface, collar;
  bool written = false;
};

// The parts of a serial mesh of the region and the environment, in its length units (of
// length_unit m), that WriteRegionMesh writes:
//   - the mesh of the region alone, as a mesher meshes a redesign of the region against Γ:
//     the region's elements and their boundary elements, with Γ's faces (between the region
//     and the environment) as boundary elements of interface_attribute;
//   - Γ, as a Gmsh 2.2 mesh of its faces with that attribute, at the mesh's geometric order
//     (2 at most), with a $PalaceInterface section of the format version, the geometric and
//     discretization (order) orders and the length unit. The text is Γ's, whatever the
//     numbering of the mesh: the nodes are numbered by their coordinates (the copies of a
//     node on a cracked boundary across Γ are one), each face is oriented with its normal
//     out of the region and starts from its least node, and the faces are in the order of
//     their nodes;
//   - the collar, the environment elements marked in collar, with their boundary elements,
//     and boundary elements of interface_attribute on their faces toward the rest of the
//     environment that have none (as a submesh of the region and the collar has them),
//     after a line of the format version: online runs add it to a mesh of the region alone.
// The boundary elements of plain_attribute (if not 0) are not written between two elements
// of the region or the collar. The meshes are written uncracked, as a mesher writes them
// and as the online run cracks them again: the copies of a vertex on the boundaries of the
// cracked attributes (see UncrackedVertices) are one, and the boundary elements on the same
// vertices with the same attribute are written once.
struct RegionMeshParts
{
  mfem::Mesh region;
  std::string interface, collar;
};
RegionMeshParts SplitRegionMesh(mfem::Mesh &mesh, const std::vector<int> &region_attributes,
                                const std::vector<char> &collar, int interface_attribute,
                                int plain_attribute, int order, double length_unit,
                                const std::vector<int> &cracked = {});

// From a conforming mesh, write next to the model at model_path, from rank 0 in mesh length
// units (coordinates times length_scale, of length_unit m), the mesh of the region alone
// (RegionMeshPath) and Γ (InterfaceMeshPath) of SplitRegionMesh, Γ with the attribute after
// the mesh's largest boundary attribute and the collar of the environment elements touching
// the marked local true DOFs, uncracked on the boundaries of the cracked attributes, and
// return the records the model holds of them. The local boundary elements marked in
// plain_bdr (if not empty) take Γ's attribute, and are not written inside the mesh of the
// region and the collar. A mesh of geometric order 3 or more gets neither (with a
// warning). Collective.
RegionMeshRecords WriteRegionMesh(const std::string &model_path,
                                  mfem::ParFiniteElementSpace &fespace,
                                  const std::vector<int> &region_attributes,
                                  const std::vector<int> &environment_attributes,
                                  const std::vector<char> &keep, double length_scale,
                                  double length_unit, const std::vector<int> &cracked,
                                  const std::vector<char> &plain_bdr = {});

// Append the records of a model's mesh of the region (of rank 0) to the model's file, and
// read them back by the calling process alone (nullopt if the model holds none, or cannot
// be read). Append is collective.
void AppendRegionMeshRecords(const std::string &model_path, MPI_Comm comm,
                             const RegionMeshRecords &records);
std::optional<RegionMeshRecords> ReadRegionMeshRecords(const std::string &model_path);

// Γ as an interface file holds it: its attribute and geometric order, its nodes, and each
// face's nodes (0-based), the corners first.
struct InterfaceFaces
{
  int attribute = 0, geometric_order = 1;
  std::vector<std::array<double, 3>> nodes;
  std::vector<std::vector<int>> faces;
  std::vector<int> corners;
};
InterfaceFaces ParseInterface(const std::string &text);

// Whether a serial mesh holds elements of the region only.
bool RegionElementsOnly(const mfem::Mesh &mesh, const std::vector<int> &region_attributes);

// A serial mesh of the region alone (as a mesher meshes a redesigned region against Γ),
// checked against a model's Γ (the text of its interface file, see SplitRegionMesh), with
// the model's collar added. Each face of Γ must be a face of the mesh's boundary, with Γ's
// nodes at geometric order 2; Γ's faces take Γ's attribute (with a boundary element where
// they have none), which no other boundary element may have. The collar's elements share
// the mesh's vertices and nodes (geometric order 2 at most) on Γ, and its boundary
// elements are added, Γ's faces under it becoming interior. Aborts at a face, a node or a
// boundary element which differs, by its position, naming the interface file.
std::unique_ptr<mfem::Mesh> AddRegionCollar(mfem::Mesh &mesh, const std::string &interface,
                                            const std::string &collar,
                                            const std::string &interface_path);

// The message of an online run on a mesh of the region alone with refinement: the model's
// interface is the offline run's Γ, refined as it ran.
inline constexpr const char *kRegionMeshRefined =
    "An online substructuring run on a mesh of the region alone takes no \"Refinement\" "
    "(adaptive, \"UniformLevels\", \"SerialUniformLevels\", \"Boxes\" or \"Spheres\"): "
    "the model's interface is the offline run's, as it refined it, which the mesh must "
    "hold "
    "as it is!";

// As a mesh is read for an online substructuring run: a mesh of the region alone gets the
// model's Γ and collar (AddRegionCollar), and then takes no refinement (see
// kRegionMeshRefined). Returns Γ's attribute, or 0 for another mesh, and sets absent to
// the boundary attributes of the model's environment that the mesh lacks. Serial.
int AddModelCollar(std::unique_ptr<mfem::Mesh> &mesh, const IoData &iodata,
                   std::vector<int> *absent = nullptr);

}  // namespace palace

#endif  // PALACE_FEM_SUBSTRUCTURE_MESH_HPP
