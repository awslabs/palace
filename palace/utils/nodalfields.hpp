// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_UTILS_NODAL_FIELDS_HPP
#define PALACE_UTILS_NODAL_FIELDS_HPP

#include <memory>
#include <string>
#include <vector>
#include <mfem.hpp>

namespace palace::mesh
{

//
// Vector fields on the nodal space of a mesh, which the mesh pipeline changes exactly as it
// changes the nodes: the velocities of the design parameters of the sensitivities, in mesh
// length units per unit of each parameter. Until the mesh is distributed, they are on the
// processes which hold the serial mesh, on a space of their own, then on each process for
// its part of the mesh, on the nodal space of the parallel mesh itself.
//
class NodalFields
{
public:
  // The positions of the DOFs of the fields, point by point, and their values, component
  // by component.
  struct Record
  {
    std::vector<double> x;
    mfem::Vector v;
  };

private:
  std::vector<std::string> names;
  int sdim = 0;
  std::unique_ptr<mfem::FiniteElementCollection> fec;
  std::unique_ptr<mfem::FiniteElementSpace> fespace;
  std::unique_ptr<mfem::GridFunction> values;

  // The positions of the DOFs, point by point, while the fields are distributed.
  std::vector<double> positions;
  std::vector<char> in_part;

  // On a parallel mesh, the field of each parameter on the nodal space of the mesh itself,
  // which the mesh updates with its nodes when it is refined or rebalanced.
  std::vector<std::unique_ptr<mfem::ParGridFunction>> nodal;

  int VDim() const { return sdim * static_cast<int>(names.size()); }
  void Reset(mfem::Mesh &mesh);
  void ResetNodal(mfem::ParMesh &pmesh);
  void EnsurePositions();

public:
  NodalFields();
  ~NodalFields();

  const auto &GetNames() const { return names; }
  const mfem::GridFunction &GetValues() const { return *values; }

  // On a parallel mesh, the field of parameter p, on the nodal space of the mesh.
  const mfem::ParGridFunction &GetNodalValues(std::size_t p) const { return *nodal[p]; }

  // Read the fields from a table of their values at the nodes of the mesh file, on the mesh
  // as read from the file, before any change.
  void Read(const std::string &path, const std::string &mesh_file, mfem::Mesh &mesh);

  // Keep the values at the vertices, before the curvature of the mesh is removed.
  void RemoveCurvature(mfem::Mesh &mesh);

  // Transfer the fields to a new mesh whose element map[e] (e without map, unless -1) is
  // element e of the current mesh, with the same vertices.
  void TransferElements(mfem::Mesh &new_mesh, const std::vector<int> *map = nullptr);

  // Transfer the fields to a new mesh whose element k lies in element parents[k] of the
  // current mesh.
  void TransferToChildren(mfem::Mesh &new_mesh, const mfem::Array<int> &parents);

  // Update the fields after a refinement or a rebalance of their mesh.
  void Update();

  // Take the fields, to reassign them on their mesh after a change which renumbers its
  // vertices or elements without moving its nodes.
  Record TakeRecord();
  void Reassign(mfem::Mesh &mesh, const Record &record);

  // On a process with the serial mesh, the positions and values of the DOFs of the fields
  // on a part of the mesh, given by its elements, which SetPart reassigns on the parallel
  // mesh of the part, whose DOFs may be numbered otherwise.
  std::vector<double> ExtractPart(const std::vector<int> &elements);
  void SetPart(mfem::ParMesh &pmesh, const std::vector<double> &part);

  // Gather the fields on the root, on the serial mesh of their parallel mesh (from
  // GetSerialMesh(0) on every process). Collective.
  void Gather(mfem::Mesh &serial_mesh);

  // Move the fields onto a copy of their mesh.
  void Copy(mfem::Mesh &mesh);

  // Release the fields before their mesh is destroyed.
  void Release();

  // Broadcast the names and the space of the fields from the root. Collective.
  void Broadcast(MPI_Comm comm);
};

// The nodes of the file of a mesh read from it, point by point (ordered byVDIM): those of
// the mesh, except for a Gmsh mesh of third order or higher, whose uniformly spaced nodes
// MFEM's reader moves to the points of its basis.
std::unique_ptr<mfem::GridFunction> FileNodes(const mfem::Mesh &mesh,
                                              const std::string &mesh_file);

// Whether MFEM's reader moved the nodes of the file of a mesh (see FileNodes).
bool MovedFileNodes(const mfem::Mesh &mesh, const std::string &mesh_file);

}  // namespace palace::mesh

#endif  // PALACE_UTILS_NODAL_FIELDS_HPP
