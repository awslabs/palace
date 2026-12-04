// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_CUT_CELL_OUTPUT_HPP
#define PALACE_MODELS_CUT_CELL_OUTPUT_HPP

#include <filesystem>
#include <vector>
#include <mfem.hpp>
#include "models/cutcellrule.hpp"

namespace palace
{

class IoData;
class MaterialOperator;

namespace cutcell
{

// The cells of Solver.Electrostatic.CellMatrix, one a slot of OwnedSlots, in the mesh's
// nondimensional coordinates: 3D from the Signature rows of the ownership group (the
// product's own reader, its radius and tie tolerance; a group with Boundary rows refused),
// 2D from the inline sites (the reader's tie tolerance 1e-12 max(Radius, 1), in mesh units:
// the 1 is one mesh unit, the reader's convention kept so that the 2D tie equals
// SelectSlot's; basis NONE, roundoff, at most 5e-7 R even for a mesh in metres). REFUSED BY
// NAME: an owned slot with no segment, and in 2D a site with no boundary node of the meshed
// domain within 1e-9 Radius (the reader's own plane guard, relative to R; ruling P7-R56).
std::vector<CellIndicator> ConfiguredCells(const IoData &iodata, mfem::ParMesh &mesh);

// CALLER 1's OUTPUT (the builders' legs): for every owned slot at levels 2 and 3,
// cell-response-matrix.csv (Slot, Level, basis_i, basis_j, D_ij (J): the upper triangle of
// the cell matrix over every source the leg holds; 2D: J for a slice of length Lc, as
// Palace's 2D energies) and cell-volume.csv (Slot, Level, the volume (m^3; 2D: the area,
// m^2) and the centroid (m)), in the precision of domain-response-matrix.csv. An
// axisymmetric (r, z) run writes the revolved cell's: D in J of the whole revolution, as
// domain-response-matrix.csv, V in m^3, and the mean (r, z) over that volume.
void WriteCellMatrices(const IoData &iodata, const MaterialOperator &mat_op,
                       mfem::ParFiniteElementSpace &fespace,
                       const std::vector<const mfem::Vector *> &fields,
                       const std::vector<int> &basis_indices,
                       const std::filesystem::path &post_dir);

}  // namespace cutcell

}  // namespace palace

#endif  // PALACE_MODELS_CUT_CELL_OUTPUT_HPP
