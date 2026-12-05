// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_RESPONSE_TABLES_HPP
#define PALACE_MODELS_RESPONSE_TABLES_HPP

#include <cstddef>
#include <filesystem>
#include <limits>
#include "utils/tablecsv.hpp"

namespace palace
{

// The digits after the point (ColumnOptions::float_precision, fmt's "e" precision) of a
// table whose doubles a reader must get back exactly: 16, that is 17 significant digits.
// 17 significant digits return every binary64 value exactly: a double has 53 bits of
// significand and 10^(17 - 1) > 2^53, so the decimal steps at 17 digits are finer than the
// gaps between doubles and the double nearest the printed number is the number printed
// (16 digits do not suffice: 10^15 < 2^53). The library builders turn the response tables
// below into the stored arrays of a library entry and check an entry by energy identities
// whose terms can cancel by four orders of magnitude; at Palace's default 13 significant
// digits that rounding alone can exceed the stored check's bar.
inline constexpr std::size_t kRoundTripFloatPrecision = 16;
static_assert(kRoundTripFloatPrecision + 1 == std::numeric_limits<double>::max_digits10);

// The tables of the electrostatic response mode, each with its columns in file order (the
// integer index columns exact, every other column at kRoundTripFloatPrecision); a caller
// reserves and fills the rows.

// surface-response-matrix.csv: interface, edge, R (m), basis_i, basis_j and the six Q
// columns (Q_ij, its normal and tangential parts; Q_total_ij and its parts; J).
TableWithCSVFile SurfaceResponseMatrixTable(const std::filesystem::path &post_dir);

// domain-response-matrix.csv: basis_i, basis_j, Q_ij (J).
TableWithCSVFile DomainResponseMatrixTable(const std::filesystem::path &post_dir);

// cell-response-matrix.csv (Solver.Electrostatic.CellMatrix): Slot, Level, basis_i,
// basis_j, D_ij (J).
TableWithCSVFile CellResponseMatrixTable(const std::filesystem::path &post_dir);

// cell-volume.csv (Solver.Electrostatic.CellMatrix): Slot, Level, the cell's volume
// "V (m^3)" (3D and axisymmetric runs) or area "A (m^2)" (2D), and its centroid's x (m),
// y (m) and, in 3D, z (m); the centroid columns are named "x", "y", "z" in the table.
TableWithCSVFile CellVolumeTable(const std::filesystem::path &post_dir, int dim,
                                 bool axisymmetric);

}  // namespace palace

#endif  // PALACE_MODELS_RESPONSE_TABLES_HPP
