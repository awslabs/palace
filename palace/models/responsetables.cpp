// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "responsetables.hpp"

#include <string>

namespace palace
{

namespace
{

// A table writing post_dir / name with every float column at kRoundTripFloatPrecision.
TableWithCSVFile RoundTripTable(const std::filesystem::path &post_dir, const char *name)
{
  TableWithCSVFile output((post_dir / name).string());
  output.table.col_options.float_precision = kRoundTripFloatPrecision;
  return output;
}

}  // namespace

TableWithCSVFile SurfaceResponseMatrixTable(const std::filesystem::path &post_dir)
{
  auto output = RoundTripTable(post_dir, "surface-response-matrix.csv");
  output.table.insert(Column::Integer("interface", "interface"));
  output.table.insert(Column::Integer("edge", "edge"));
  output.table.insert("distance", "R (m)");
  output.table.insert(Column::Integer("basis_i", "basis_i"));
  output.table.insert(Column::Integer("basis_j", "basis_j"));
  output.table.insert("Q", "Q_ij (J)");
  output.table.insert("Q_normal", "Q_ij normal (J)");
  output.table.insert("Q_tangential", "Q_ij tangential (J)");
  output.table.insert("Q_total", "Q_total_ij (J)");
  output.table.insert("Q_total_normal", "Q_total_ij normal (J)");
  output.table.insert("Q_total_tangential", "Q_total_ij tangential (J)");
  return output;
}

TableWithCSVFile DomainResponseMatrixTable(const std::filesystem::path &post_dir)
{
  auto output = RoundTripTable(post_dir, "domain-response-matrix.csv");
  output.table.insert(Column::Integer("basis_i", "basis_i"));
  output.table.insert(Column::Integer("basis_j", "basis_j"));
  output.table.insert("Q", "Q_ij (J)");
  return output;
}

TableWithCSVFile CellResponseMatrixTable(const std::filesystem::path &post_dir)
{
  auto output = RoundTripTable(post_dir, "cell-response-matrix.csv");
  output.table.insert(Column::Integer("slot", "Slot"));
  output.table.insert(Column::Integer("level", "Level"));
  output.table.insert(Column::Integer("basis_i", "basis_i"));
  output.table.insert(Column::Integer("basis_j", "basis_j"));
  output.table.insert("D", "D_ij (J)");
  return output;
}

TableWithCSVFile CellVolumeTable(const std::filesystem::path &post_dir, int dim,
                                 bool axisymmetric)
{
  auto output = RoundTripTable(post_dir, "cell-volume.csv");
  output.table.insert(Column::Integer("slot", "Slot"));
  output.table.insert(Column::Integer("level", "Level"));
  output.table.insert("V", (dim == 3 || axisymmetric) ? "V (m^3)" : "A (m^2)");
  const char *axes[3] = {"x", "y", "z"};
  for (int d = 0; d < dim; d++)
  {
    output.table.insert(axes[d], std::string(axes[d]) + " (m)");
  }
  return output;
}

}  // namespace palace
