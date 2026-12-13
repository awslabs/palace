// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_FEM_LINEARFORM_HPP
#define PALACE_FEM_LINEARFORM_HPP

#include <memory>
#include <vector>
#include <mfem.hpp>
#include "linalg/vector.hpp"

namespace palace
{

class FiniteElementSpace;

// Assemble scalar (Q, v) and H(curl) (Q, v) loads using libCEED's transpose basis
// and element restrictions. General MFEM coefficients are evaluated on the host at
// assembly time; no element load vectors or host contractions with the test basis
// are formed. Boundary loads require a full-dimensional mesh.
// Coefficients and the finite element space must outlive this form. Markers are copied.
// Point/delta loads require their specialized integrators and are not supported here.
class LinearForm
{
private:
  struct Integrator
  {
    mfem::Coefficient *scalar;
    mfem::VectorCoefficient *vector;
    bool boundary;
    bool restricted;
    mfem::Array<int> marker;
  };

  struct AssemblyData;
  mutable std::vector<std::unique_ptr<AssemblyData>> assembly_data;

  const FiniteElementSpace &fespace;
  std::vector<Integrator> integrators;

  void AddIntegrator(mfem::Coefficient *scalar, mfem::VectorCoefficient *vector,
                     bool boundary, const mfem::Array<int> *marker);

public:
  explicit LinearForm(const FiniteElementSpace &fespace);
  ~LinearForm();
  LinearForm(const LinearForm &) = delete;
  LinearForm &operator=(const LinearForm &) = delete;

  void AddDomainIntegrator(mfem::Coefficient &Q, const mfem::Array<int> *marker = nullptr)
  {
    AddIntegrator(&Q, nullptr, false, marker);
  }
  void AddDomainIntegrator(mfem::VectorCoefficient &Q,
                           const mfem::Array<int> *marker = nullptr)
  {
    AddIntegrator(nullptr, &Q, false, marker);
  }
  void AddBoundaryIntegrator(mfem::Coefficient &Q, const mfem::Array<int> *marker = nullptr)
  {
    AddIntegrator(&Q, nullptr, true, marker);
  }
  void AddBoundaryIntegrator(mfem::VectorCoefficient &Q,
                             const mfem::Array<int> *marker = nullptr)
  {
    AddIntegrator(nullptr, &Q, true, marker);
  }

  // Overwrite the local (L-)vector. Each call re-evaluates the coefficients, including
  // their current time. True-DOF assembly is performed by the caller with P^T.
  void Assemble(Vector &rhs) const;
};

}  // namespace palace

#endif  // PALACE_FEM_LINEARFORM_HPP
