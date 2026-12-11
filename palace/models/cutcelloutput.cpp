// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "cutcelloutput.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <string>
#include "fem/mesh.hpp"
#include "models/materialoperator.hpp"
#include "models/responsetables.hpp"
#include "utils/communication.hpp"
#include "utils/interfaceownership.hpp"
#include "utils/iodata.hpp"
#include "utils/tablecsv.hpp"

namespace palace::cutcell
{

namespace
{

// The smallest distance from a point to a vertex of a boundary element of the mesh (the
// vertices mapped through the element transformation: the Nodes when the mesh has them).
double DistanceToBoundaryNodes(mfem::ParMesh &mesh, const double *x)
{
  const int dim = mesh.SpaceDimension();
  double best = mfem::infinity();
  mfem::Vector X(dim);
  for (int be = 0; be < mesh.GetNBE(); be++)
  {
    auto &T = *mesh.GetBdrElementTransformation(be);
    const auto &vertices = *mfem::Geometries.GetVertices(T.GetGeometryType());
    for (int v = 0; v < vertices.GetNPoints(); v++)
    {
      T.Transform(vertices.IntPoint(v), X);
      double squared = 0.0;
      for (int d = 0; d < dim; d++)
      {
        squared += (X(d) - x[d]) * (X(d) - x[d]);
      }
      best = std::min(best, std::sqrt(squared));
    }
  }
  Mpi::GlobalMin(1, &best, mesh.GetComm());
  return best;
}

}  // namespace

std::vector<CellIndicator> ConfiguredCells(const IoData &iodata, mfem::ParMesh &mesh)
{
  const auto &data = *iodata.solver.electrostatic.cell_matrix;
  const int dim = mesh.SpaceDimension();
  const double scale = iodata.units.GetMeshLengthRelativeScale();
  std::vector<Segment> segments;
  double radius = 0.0, tolerance = 0.0;
  if (dim == 3)
  {
    MFEM_VERIFY(!data.ownership_data_file.empty() && data.ownership_group >= 0,
                "Electrostatic \"CellMatrix\" on a 3D mesh needs \"OwnershipDataFile\" and "
                "\"OwnershipGroup\"!");
    const InterfaceOwnershipPartition ownership(data.ownership_data_file,
                                                data.ownership_group, scale);
    MFEM_VERIFY(
        !ownership.Hierarchical(),
        "Electrostatic \"CellMatrix\": the cell reads Signature rows only; ownership "
        "group "
            << data.ownership_group << " has Boundary rows!");
    for (const auto &row : ownership.SignatureRows())
    {
      segments.push_back({row.slot, row.first, row.direction});
    }
    radius = ownership.Radius();
    tolerance = ownership.SignatureTolerance();
  }
  else
  {
    MFEM_VERIFY(
        !data.sites.empty() && data.radius > 0.0,
        "Electrostatic \"CellMatrix\" on a 2D mesh needs \"Sites\" and \"Radius\"!");
    radius = data.radius / scale;
    tolerance = 1e-12 * std::max(data.radius, 1.0) / scale;
    for (const auto &site : data.sites)
    {
      MFEM_VERIFY(site.slot >= 0, "Electrostatic \"CellMatrix\" site slots must be >= 0!");
      const double x[2] = {site.x / scale, site.y / scale};
      const double distance = DistanceToBoundaryNodes(mesh, x);
      MFEM_VERIFY(distance <= 1e-9 * radius,
                  "Electrostatic \"CellMatrix\" site ("
                      << site.x << ", " << site.y << ") of slot " << site.slot
                      << " is not on the boundary of the meshed domain (no boundary node "
                         "within 1e-9 Radius; the nearest at "
                      << distance * scale << " mesh units): a site off the metal's edge!");
      segments.push_back({site.slot, {x[0], x[1], 0.0}, {0.0, 0.0, 0.0}});
    }
  }
  std::vector<CellIndicator> cells;
  for (const int slot : data.owned_slots)
  {
    MFEM_VERIFY(std::any_of(segments.begin(), segments.end(),
                            [slot](const Segment &s) { return s.slot == slot; }),
                "Electrostatic \"CellMatrix\" owned slot " << slot << " has no segment!");
    cells.emplace_back(segments, radius, tolerance, slot, dim);
  }
  return cells;
}

void WriteCellMatrices(const IoData &iodata, const MaterialOperator &mat_op,
                       mfem::ParFiniteElementSpace &fespace,
                       const std::vector<const mfem::Vector *> &fields,
                       const std::vector<int> &basis_indices,
                       const std::filesystem::path &post_dir)
{
  using VT = Units::ValueType;
  const auto start = std::chrono::steady_clock::now();
  auto &mesh = *fespace.GetParMesh();
  const int dim = mesh.SpaceDimension();
  // An axisymmetric (r, z) run: the flag of the mesh the domain operators were assembled on
  // (their geometry factors carry 2 pi x); the cell's rows are then the revolved cell's.
  const bool axisymmetric = mat_op.GetMesh().IsAxisymmetric();
  const auto cells = ConfiguredCells(iodata, mesh);
  const bool root = Mpi::Root(mesh.GetComm());
  const Permittivity epsilon = [&mat_op, dim](int attribute, mfem::DenseMatrix &eps)
  {
    const auto tensor = mat_op.GetPermittivityReal(attribute);
    eps.SetSize(dim);
    for (int i = 0; i < dim; i++)
    {
      for (int j = 0; j < dim; j++)
      {
        eps(i, j) = tensor(i, j);
      }
    }
  };
  TableWithCSVFile matrix_output, volume_output;
  const char *axes[3] = {"x", "y", "z"};
  if (root)
  {
    matrix_output = CellResponseMatrixTable(post_dir);
    volume_output = CellVolumeTable(post_dir, dim, axisymmetric);
  }
  const double length = iodata.units.Dimensionalize<VT::LENGTH>(1.0);
  const int n = static_cast<int>(fields.size());
  std::int64_t points_kept = 0, points_past_cap = 0, handed_out = 0;
  int givers = 0, takers = 0;
  for (const auto &cell : cells)
  {
    const auto result = AssembleCellMatrix(fespace, fields, epsilon, cell, axisymmetric);
    points_kept += result.points_kept;
    points_past_cap += result.points_past_cap;
    handed_out += result.elements_handed_out;
    givers = std::max(givers, result.givers);
    takers = std::max(takers, result.takers);
    MFEM_VERIFY(result.moments[0][0] > 0.0 && result.moments[1][0] > 0.0,
                "Electrostatic \"CellMatrix\": the cell of owned slot "
                    << cell.Slot() << " holds no meshed volume!");
    if (!root)
    {
      continue;
    }
    for (int l = 0; l < 2; l++)
    {
      for (int i = 0; i < n; i++)
      {
        for (int j = i; j < n; j++)
        {
          matrix_output.table["slot"] << cell.Slot();
          matrix_output.table["level"] << kLevels[l];
          matrix_output.table["basis_i"] << basis_indices[i];
          matrix_output.table["basis_j"] << basis_indices[j];
          matrix_output.table["D"]
              << iodata.units.Dimensionalize<VT::ENERGY>(result.matrix[l](i, j));
        }
      }
      const auto &m = result.moments[l];
      volume_output.table["slot"] << cell.Slot();
      volume_output.table["level"] << kLevels[l];
      volume_output.table["V"] << m[0] * std::pow(length, dim + (axisymmetric ? 1 : 0));
      for (int d = 0; d < dim; d++)
      {
        volume_output.table[axes[d]] << m[d + 1] / m[0] * length;
      }
    }
  }
  if (root)
  {
    matrix_output.WriteFullTableTrunc();
    volume_output.WriteFullTableTrunc();
  }
  const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - start;
  Mpi::Print(
      mesh.GetComm(),
      " Cut-cell matrices: {:d} owned slot(s), {:d} sources, levels 2 and 3: {:.2f} s\n",
      static_cast<int>(cells.size()), n, elapsed.count());
  Mpi::Print(
      mesh.GetComm(),
      " Cut-cell matrices' basis values: kept at {:d} points, {:d} evaluated past the "
      "cap of {:d} a table (over the processes and cells)\n",
      points_kept, points_past_cap, ReferenceValueTable::kMaxPoints);
  Mpi::Print(
      mesh.GetComm(),
      " Cut-cell matrices' spread: {:d} elements handed out (over the cells), by at most "
      "{:d} giver(s) to {:d} taker(s) a cell\n",
      handed_out, givers, takers);
}

}  // namespace palace::cutcell
