// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_SURFACE_IMPEDANCE_OPERATOR_HPP
#define PALACE_MODELS_SURFACE_IMPEDANCE_OPERATOR_HPP

#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <mfem.hpp>
#include "utils/configfile.hpp"
#include "utils/precision.hpp"

namespace palace
{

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
    real_t Rs, Ls, Cs;
    mfem::Array<int> attr_list;
    std::unordered_map<int, real_t> attr_scaling;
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
  void AddStiffnessBdrCoefficients(real_t coeff, MaterialPropertyCoefficient &fb);
  void AddDampingBdrCoefficients(real_t coeff, MaterialPropertyCoefficient &fb);
  void AddMassBdrCoefficients(real_t coeff, MaterialPropertyCoefficient &fb);
};

}  // namespace palace

#endif  // PALACE_MODELS_SURFACE_IMPEDANCE_OPERATOR_HPP
