// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_CURRENT_DIPOLE_OPERATOR_HPP
#define PALACE_MODELS_CURRENT_DIPOLE_OPERATOR_HPP

#include <map>
#include <memory>
#include <vector>
#include <mfem.hpp>
#include "models/floquetphase.hpp"

namespace palace
{

class IoData;
class SumVectorCoefficient;
class Units;

namespace config
{

struct CurrentDipoleData;

}  // namespace config

// Helper class for current dipole sources in a model.
class CurrentDipoleData
{
public:
  // Current dipole properties (stored in nondimensional form).
  mfem::Vector direction;  // Normalized direction vector
  double moment;           // Dipole moment magnitude
  mfem::Vector center;     // Dipole center position

  // Coefficients stored with data given unique status of delta coefficient: the source, and
  // its imaginary part with a Floquet phase.
  mfem::VectorDeltaCoefficient coef, coef_imag;

  // The Floquet phase of the source, if it has one.
  FloquetPhase floquet_phase;

public:
  CurrentDipoleData(const config::CurrentDipoleData &data, const mfem::ParMesh &mesh,
                    const class Units &units);
};

//
// A class handling current dipole sources and their excitation.
//
class CurrentDipoleOperator
{
private:
  // Mapping from dipole index to data structure containing dipole information.
  std::map<int, CurrentDipoleData> dipoles;

  void SetUpDipoleProperties(const std::map<int, config::CurrentDipoleData> &current_dipole,
                             const mfem::ParMesh &mesh, const Units &units);
  void PrintDipoleInfo(const Units &units, const mfem::ParMesh &mesh);

public:
  CurrentDipoleOperator(const std::map<int, config::CurrentDipoleData> &current_dipole,
                        const Units &units, const mfem::ParMesh &mesh);
  CurrentDipoleOperator(const IoData &iodata, const mfem::ParMesh &mesh);

  // Access data structures for current dipoles.
  auto begin() const { return dipoles.begin(); }
  auto end() const { return dipoles.end(); }
  auto rbegin() const { return dipoles.rbegin(); }
  auto rend() const { return dipoles.rend(); }
  auto Size() const { return dipoles.size(); }
  bool Empty() const { return dipoles.empty(); }

  // Give the dipoles the phase of the Floquet wave vector.
  void SetUpFloquetPhase(const MaterialOperator &mat_op);
  bool HasFloquetPhase() const;

  // Add integrators directly to a LinearForm
  void AddExcitationDomainIntegrator(int idx, mfem::LinearForm &rhs);

  // Add the integrators of all dipoles, those of the imaginary part to rhs_imag,
  // which is only used with a Floquet phase. The angular frequency is only used if it
  // depends on it.
  void AddExcitationDomainIntegrators(mfem::LinearForm &rhs, mfem::LinearForm *rhs_imag,
                                      double omega);
};

}  // namespace palace

#endif  // PALACE_MODELS_CURRENT_DIPOLE_OPERATOR_HPP
