// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_SURFACE_IMPEDANCE_OPERATOR_HPP
#define PALACE_MODELS_SURFACE_IMPEDANCE_OPERATOR_HPP

#include <memory>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <mfem.hpp>
#include "linalg/operator.hpp"
#include "utils/configfile.hpp"

namespace palace
{

class FiniteElementSpace;
class IoData;
class MaterialOperator;
class MaterialPropertyCoefficient;
class Units;

//
// A class handling impedance boundaries.
//
class SurfaceImpedanceOperator
{
private:
  // Reference to material property data (not owned).
  const MaterialOperator &mat_op;

  // Surface properties for impedance boundary attributes: surface resistance, capacitance,
  // and inductance.
  struct ImpedanceData
  {
    double Rs, Ls, Cs;
    mfem::Array<int> attr_list;
    std::unordered_map<int, double> attr_scaling;
  };
  std::vector<ImpedanceData> boundaries;

  void SetUpBoundaryProperties(const std::vector<config::ImpedanceData> &impedance,
                               const std::unordered_set<int> &split_attributes,
                               const mfem::ParMesh &mesh);
  void PrintBoundaryInfo(const Units &units, const mfem::ParMesh &mesh);

public:
  SurfaceImpedanceOperator(const std::vector<config::ImpedanceData> &impedance,
                           const std::unordered_set<int> &split_attributes,
                           const Units &units, const MaterialOperator &mat_op,
                           const mfem::ParMesh &mesh);
  SurfaceImpedanceOperator(const IoData &iodata, const MaterialOperator &mat_op,
                           const mfem::ParMesh &mesh);

  // Returns array of surface impedance attributes.
  mfem::Array<int> GetAttrList() const;
  mfem::Array<int> GetRsAttrList() const;
  mfem::Array<int> GetLsAttrList() const;
  mfem::Array<int> GetCsAttrList() const;

  // Add contributions to system matrices from impedance boundaries with nonzero inductance,
  // resistance, and/or capacitance. For boundaries with more than R/L/C, impedances add in
  // parallel.
  void AddStiffnessBdrCoefficients(double coeff, MaterialPropertyCoefficient &fb) const;
  void AddDampingBdrCoefficients(double coeff, MaterialPropertyCoefficient &fb) const;
  void AddMassBdrCoefficients(double coeff, MaterialPropertyCoefficient &fb) const;

  // Boundary mass matrices of Cs and 1/Ls on the H(curl) space, or on the H1 space of the
  // out-of-plane E of mode analysis, for the energy stored in the boundaries outside of the
  // PML regions. Null, on every process, without boundaries with a nonzero Cs or Ls.
  std::unique_ptr<Operator>
  GetCapacitanceMassMatrix(const FiniteElementSpace &fespace) const;
  std::unique_ptr<Operator>
  GetInverseInductanceMassMatrix(const FiniteElementSpace &fespace) const;
};

}  // namespace palace

#endif  // PALACE_MODELS_SURFACE_IMPEDANCE_OPERATOR_HPP
