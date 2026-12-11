// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_SENSITIVITY_HPP
#define PALACE_MODELS_SENSITIVITY_HPP

#include <array>
#include <filesystem>
#include <functional>
#include <memory>
#include <string>
#include <vector>
#include <mfem.hpp>
#include <nlohmann/json_fwd.hpp>
#include "linalg/vector.hpp"

namespace palace
{

class IoData;
class Mesh;

namespace mesh
{
class NodalFields;
}  // namespace mesh

//
// The velocities of the design parameters at the mesh nodes: the design velocities which
// the mesh pipeline carries with the mesh, as it does its nodes.
//
class DesignVelocities
{
private:
  const mfem::ParMesh &mesh;
  std::vector<std::string> names;

  // The velocity of each parameter on the nodal space of the mesh, as the mesh carries it
  // in its fields, which outlive this object, in mesh length units per unit of the
  // parameter, and the mesh length units of a nondimensional length.
  std::vector<const mfem::ParGridFunction *> velocities;
  double scale = 1.0;

  // The DOFs of the nodal space at the true DOFs this process owns, and those true DOFs.
  std::vector<int> owned_vdofs, owned_tdofs;

  // A copy of the mesh, whose nodes move for the derivatives of its geometry.
  mutable std::unique_ptr<mfem::ParMesh> moved_mesh;

public:
  DesignVelocities(const mesh::NodalFields *fields, const IoData &iodata, const Mesh &mesh);
  ~DesignVelocities();

  const auto &GetNames() const { return names; }
  auto Size() const { return names.size(); }
  // The velocity of parameter p on the true DOFs of the mesh nodal space, in nondimensional
  // length units per unit of the parameter.
  Vector GetVelocity(std::size_t p) const;

  // The derivatives with respect to each parameter of a quantity with gradient g with
  // respect to the node positions, on the true DOFs of the mesh nodal space.
  std::vector<double> Contract(const Vector &g) const;

  // The derivatives [p][k] with respect to parameter p of geometric quantities f_k of the
  // mesh, by central differences on the mesh moved along the velocity. f is collective.
  std::vector<std::vector<double>>
  Differentiate(const std::function<std::vector<double>(const mfem::ParMesh &)> &f) const;
};

//
// The gradients of outputs with respect to the positions of the mesh nodes, at the owned
// true DOFs of the mesh nodal space (config["Sensitivity"]["Gradient"]). The derivative of
// an output along a velocity is the sum over the nodes of the dot product of its gradient
// with the velocity there, for any number of velocities, without a table of them.
//
class NodalGradients
{
private:
  const mfem::ParMesh &mesh;

  // The true DOFs of the components of each owned node (-1 for components beyond the space
  // dimension), and the mesh length units of a nondimensional length.
  std::vector<std::array<int, 3>> tdofs;
  double scale;

  // The description of each output, and this process's parts of the file as bytes: the
  // positions of the owned nodes in mesh length units, then the gradient of each output in
  // its unit per mesh length unit, three values per node.
  std::vector<nlohmann::json> outputs;
  std::vector<std::string> parts;

public:
  NodalGradients(const IoData &iodata, const Mesh &mesh);
  ~NodalGradients();

  // Add the gradient g of an output described by entry, on the true DOFs of the mesh nodal
  // space in nondimensional units, times unit, the dimensional unit of the output.
  void Add(nlohmann::json entry, const Vector &g, double unit);

  // Write the positions of the nodes and the gradients to sensitivity-gradient.bin in
  // post_dir, and return their description for sensitivity.json. Collective.
  nlohmann::json Write(const std::filesystem::path &post_dir) const;
};

// The products u_jᵀ op u_i of L-vectors, for a symmetric operator.
mfem::DenseMatrix GramMatrix(const mfem::Operator &op, const std::vector<Vector> &u,
                             MPI_Comm comm);

// A dense matrix as a JSON array of its rows, times a scale.
nlohmann::json ToJson(const mfem::DenseMatrix &A, double scale);

// The names of the derivatives with respect to a relative change of a property of material
// m (0-based) or of an element (R, L or C) of lumped port idx.
std::string MaterialDerivativeName(int m, const std::string &property);
std::string LumpedPortDerivativeName(int idx, const std::string &element);

// The names of the derivatives with respect to a relative change of the width of element e
// (0-based) of a lumped port or a surface current source.
std::string LumpedPortWidthDerivativeName(int idx, int e);
std::string SurfaceCurrentWidthDerivativeName(int idx, int e);

// Write the sensitivities to sensitivity.json in the given directory, from the root, with
// the gradients if given. Collective.
void WriteSensitivities(nlohmann::json sensitivities, const std::filesystem::path &post_dir,
                        MPI_Comm comm, const NodalGradients *gradients = nullptr);

}  // namespace palace

#endif  // PALACE_MODELS_SENSITIVITY_HPP
