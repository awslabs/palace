// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "sensitivity.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <fmt/format.h>
#include <nlohmann/json.hpp>
#include "fem/mesh.hpp"
#include "linalg/vector.hpp"
#include "utils/communication.hpp"
#include "utils/iodata.hpp"
#include "utils/nodalfields.hpp"
#include "utils/outputdir.hpp"

namespace palace
{

DesignVelocities::DesignVelocities(const mesh::NodalFields *fields, const IoData &iodata,
                                   const Mesh &mesh)
  : mesh(mesh.Get()), scale(iodata.units.GetMeshLengthRelativeScale())
{
  if (!fields)
  {
    return;
  }
  names = fields->GetNames();
  const auto *nodal_fespace =
      dynamic_cast<const mfem::ParFiniteElementSpace *>(this->mesh.GetNodes()->FESpace());
  for (std::size_t p = 0; p < names.size(); p++)
  {
    const auto &values = fields->GetNodalValues(p);
    MFEM_VERIFY(nodal_fespace && values.ParFESpace() == nodal_fespace,
                "The design velocities are not on the nodal space of the mesh!");
    velocities.push_back(&values);
  }
  for (int vdof = 0; vdof < nodal_fespace->GetVSize(); vdof++)
  {
    if (const int tdof = nodal_fespace->GetLocalTDofNumber(vdof); tdof >= 0)
    {
      owned_vdofs.push_back(vdof);
      owned_tdofs.push_back(tdof);
    }
  }
}

DesignVelocities::~DesignVelocities() = default;

Vector DesignVelocities::GetVelocity(std::size_t p) const
{
  const auto &nodal_fespace = *velocities[p]->ParFESpace();
  Vector V(nodal_fespace.GetTrueVSize());
  V.UseDevice(true);
  V = 0.0;
  const auto *h_v = velocities[p]->HostRead();
  auto *h_V = V.HostReadWrite();
  for (std::size_t k = 0; k < owned_vdofs.size(); k++)
  {
    h_V[owned_tdofs[k]] = h_v[owned_vdofs[k]] / scale;
  }
  return V;
}

std::vector<double> DesignVelocities::Contract(const Vector &g) const
{
  std::vector<double> d(Size(), 0.0);
  const auto *h_g = g.HostRead();
  for (std::size_t p = 0; p < Size(); p++)
  {
    const auto *h_v = velocities[p]->HostRead();
    double s = 0.0;
    for (std::size_t k = 0; k < owned_vdofs.size(); k++)
    {
      s += h_g[owned_tdofs[k]] * h_v[owned_vdofs[k]];
    }
    d[p] = s / scale;
  }
  Mpi::GlobalSum(static_cast<int>(d.size()), d.data(), mesh.GetComm());
  return d;
}

std::vector<std::vector<double>> DesignVelocities::Differentiate(
    const std::function<std::vector<double>(const mfem::ParMesh &)> &f) const
{
  std::vector<std::vector<double>> d(Size());
  if (Size() == 0)
  {
    return d;
  }
  if (!moved_mesh)
  {
    moved_mesh = std::make_unique<mfem::ParMesh>(mesh);
  }
  const auto comm = mesh.GetComm();
  const auto &X = *mesh.GetNodes();
  auto &nodes = *moved_mesh->GetNodes();
  const auto &nodal_fespace = *X.FESpace();
  const int sdim = mesh.SpaceDimension();

  // Steps which move the nodes by a small fraction of the size of the mesh.
  std::array<double, 3> lo, hi;
  lo.fill(std::numeric_limits<double>::max());
  hi.fill(std::numeric_limits<double>::lowest());
  const auto *h_X = X.HostRead();
  for (int i = 0; i < nodal_fespace.GetNDofs(); i++)
  {
    for (int c = 0; c < sdim; c++)
    {
      const double x = h_X[nodal_fespace.DofToVDof(i, c)];
      lo[c] = std::min(lo[c], x);
      hi[c] = std::max(hi[c], x);
    }
  }
  Mpi::GlobalMin(sdim, lo.data(), comm);
  Mpi::GlobalMax(sdim, hi.data(), comm);
  double extent = 0.0;
  for (int c = 0; c < sdim; c++)
  {
    extent = std::max(extent, hi[c] - lo[c]);
  }

  mfem::Vector V_l(nodal_fespace.GetVSize());
  for (std::size_t p = 0; p < Size(); p++)
  {
    const auto V = GetVelocity(p);
    double v_max = V.Normlinf();
    Mpi::GlobalMax(1, &v_max, comm);
    const double h = (v_max > 0.0) ? 1.0e-6 * extent / v_max : 1.0;
    nodal_fespace.GetProlongationMatrix()->Mult(V, V_l);
    auto Evaluate = [&](double t)
    {
      nodes = X;
      nodes.Add(t, V_l);
      moved_mesh->NodesUpdated();
      return f(*moved_mesh);
    };
    const auto fp = Evaluate(h), fm = Evaluate(-h);
    MFEM_ASSERT(fp.size() == fm.size(), "Geometric quantities changed in number!");
    d[p].resize(fp.size());
    for (std::size_t k = 0; k < fp.size(); k++)
    {
      d[p][k] = (fp[k] - fm[k]) / (2.0 * h);
    }
  }
  nodes = X;
  moved_mesh->NodesUpdated();
  return d;
}

mfem::DenseMatrix GramMatrix(const mfem::Operator &op, const std::vector<Vector> &u,
                             MPI_Comm comm)
{
  const int n = static_cast<int>(u.size());
  mfem::DenseMatrix G(n);
  G = 0.0;
  Vector y(op.Height());
  y.UseDevice(true);
  for (int i = 0; i < n; i++)
  {
    op.Mult(u[i], y);
    for (int j = i; j < n; j++)
    {
      G(i, j) = linalg::LocalDot(u[j], y);
    }
  }
  Mpi::GlobalSum(n * n, G.Data(), comm);
  for (int i = 0; i < n; i++)
  {
    for (int j = 0; j < i; j++)
    {
      G(i, j) = G(j, i);
    }
  }
  return G;
}

nlohmann::json ToJson(const mfem::DenseMatrix &A, double scale)
{
  auto rows = nlohmann::json::array();
  for (int i = 0; i < A.Height(); i++)
  {
    auto &row = rows.emplace_back(nlohmann::json::array());
    for (int j = 0; j < A.Width(); j++)
    {
      row.push_back(A(i, j) * scale);
    }
  }
  return rows;
}

std::string MaterialDerivativeName(int m, const std::string &property)
{
  return fmt::format("Materials[{:d}].{}", m + 1, property);
}

std::string LumpedPortDerivativeName(int idx, const std::string &element)
{
  return fmt::format("LumpedPorts[{:d}].{}", idx, element);
}

void WriteSensitivities(const nlohmann::json &sensitivities,
                        const std::filesystem::path &post_dir, MPI_Comm comm)
{
  WriteRootOutputFile(post_dir / "sensitivity.json", comm,
                      [&](std::ostream &os) { os << sensitivities.dump(2) << '\n'; });
}

}  // namespace palace
