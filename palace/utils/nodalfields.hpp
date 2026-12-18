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
// Vector fields on the nodal space of a mesh: the velocities of the design parameters of
// the sensitivities, in mesh length units per unit of each parameter, read from a table of
// their values at the nodes of the mesh file.
//
class NodalFields
{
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
