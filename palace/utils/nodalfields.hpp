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
// length units per unit of each parameter. On the serial mesh, they are on a space of
// their own.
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

  int VDim() const { return sdim * static_cast<int>(names.size()); }
  void Reset(mfem::Mesh &mesh);

public:
  NodalFields();
  ~NodalFields();

  const auto &GetNames() const { return names; }
  const mfem::GridFunction &GetValues() const { return *values; }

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

  // Release the fields before their mesh is destroyed.
  void Release();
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
