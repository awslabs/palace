// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_FEM_LINEARFORM_HPP
#define PALACE_FEM_LINEARFORM_HPP

#include <optional>
#include <vector>
#include <mfem.hpp>
#include "linalg/vector.hpp"

namespace palace
{

class FiniteElementSpace;

// Assemble scalar (Q, v) and H(curl) (Q, v) loads using libCEED's transpose basis
// and element restrictions. General MFEM coefficients and geometry Jacobians are evaluated
// on the host at assembly time; no element load vectors or host contractions with the test
// basis are formed. Embedded boundary loads use MFEM assembly. Coefficients and the finite
// element space must outlive this form. Global attribute lists are copied. Point/delta
// loads require their specialized integrators and are not supported here.
class LinearForm
{
private:
  struct Integrator
  {
    mfem::Coefficient *scalar;
    mfem::VectorCoefficient *vector;
    bool boundary;
    std::optional<std::vector<int>> attributes;
  };
  FiniteElementSpace &fespace;
  std::vector<Integrator> integrators;
  void AddIntegrator(mfem::Coefficient *scalar, mfem::VectorCoefficient *vector,
                     bool boundary, std::optional<std::vector<int>> attributes);
  void AssembleEmbedded(Vector &rhs) const;

public:
  explicit LinearForm(FiniteElementSpace &fespace) : fespace(fespace) {}
  void AddDomainIntegrator(mfem::Coefficient &Q)
  {
    AddIntegrator(&Q, nullptr, false, std::nullopt);
  }
  void AddDomainIntegratorOnAttributes(mfem::Coefficient &Q,
                                       const std::vector<int> &attributes)
  {
    AddIntegrator(&Q, nullptr, false, attributes);
  }
  void AddDomainIntegrator(mfem::VectorCoefficient &Q)
  {
    AddIntegrator(nullptr, &Q, false, std::nullopt);
  }
  void AddDomainIntegratorOnAttributes(mfem::VectorCoefficient &Q,
                                       const std::vector<int> &attributes)
  {
    AddIntegrator(nullptr, &Q, false, attributes);
  }
  void AddBoundaryIntegrator(mfem::Coefficient &Q)
  {
    AddIntegrator(&Q, nullptr, true, std::nullopt);
  }
  void AddBoundaryIntegratorOnAttributes(mfem::Coefficient &Q,
                                         const std::vector<int> &attributes)
  {
    AddIntegrator(&Q, nullptr, true, attributes);
  }
  void AddBoundaryIntegrator(mfem::VectorCoefficient &Q)
  {
    AddIntegrator(nullptr, &Q, true, std::nullopt);
  }
  void AddBoundaryIntegratorOnAttributes(mfem::VectorCoefficient &Q,
                                         const std::vector<int> &attributes)
  {
    AddIntegrator(nullptr, &Q, true, attributes);
  }

  // Overwrite the local (L-)vector. Each call re-evaluates the coefficients, including
  // their current time. True-DOF assembly is performed by the caller with P^T.
  void Assemble(Vector &rhs) const;
};

}  // namespace palace

#endif  // PALACE_FEM_LINEARFORM_HPP
