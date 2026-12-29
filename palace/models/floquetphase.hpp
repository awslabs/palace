// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_FLOQUET_PHASE_HPP
#define PALACE_MODELS_FLOQUET_PHASE_HPP

#include <complex>
#include <memory>
#include <string_view>
#include <utility>
#include <vector>
#include <mfem.hpp>

namespace palace
{

class MaterialOperator;

//
// With a Floquet wave vector k, the unknown is the periodic envelope F of the physical
// electric field E = F exp(-i k·x). Ports and current sources are defined for E: they are
// sources of F with the phase exp(i k·x), and are projected onto F with exp(-i k·x).
//

// The Floquet wave vector for the phase of a port or source, if it has one. A port which
// continues in the neighboring cells of the lattice has their phase there already, so the
// part of k along the directions it continues in is left out (PeriodicContinuation).
class FloquetPhase
{
private:
  const MaterialOperator *mat_op = nullptr;

  // Orthonormal basis of the directions in which the port continues.
  std::vector<mfem::Vector> continued;

public:
  FloquetPhase() = default;
  FloquetPhase(const MaterialOperator &mat_op, std::vector<mfem::Vector> continued)
    : mat_op(&mat_op), continued(std::move(continued))
  {
  }

  // Whether there is a phase, and whether it changes with frequency.
  explicit operator bool() const { return mat_op != nullptr; }
  bool DependsOnFrequency() const;

  // The wave vector at the given angular frequency, which is only used if it depends on it,
  // times the sign: 1 for a source of F and -1 for a projection. Empty without a phase.
  mfem::Vector GetWaveVector(double omega, int sign = 1) const;
};

// Return exp(i k·x) at a point, or at an integration point, or 1 if k is empty.
std::complex<double> EvalFloquetPhase(const mfem::Vector &k, const mfem::Vector &x);
std::complex<double> EvalFloquetPhase(const mfem::Vector &k, mfem::ElementTransformation &T,
                                      const mfem::IntegrationPoint &ip);

// Whether k has a component along any of the given unit vectors.
bool HasComponent(const mfem::Vector &k, const std::vector<mfem::Vector> &directions);

// The real or imaginary part of c exp(i k·x) times a real vector coefficient.
class FloquetPhaseCoefficient : public mfem::VectorCoefficient
{
private:
  const std::unique_ptr<mfem::VectorCoefficient> Q;
  const mfem::Vector k;
  const std::complex<double> c;
  const bool imag;

public:
  FloquetPhaseCoefficient(std::unique_ptr<mfem::VectorCoefficient> &&Q,
                          const mfem::Vector &k, std::complex<double> c, bool imag)
    : mfem::VectorCoefficient(Q->GetVDim()), Q(std::move(Q)), k(k), c(c), imag(imag)
  {
  }

  void Eval(mfem::Vector &V, mfem::ElementTransformation &T,
            const mfem::IntegrationPoint &ip) override;
};

// Finds the directions in which a port or source continues in the neighboring cells, from
// the mesh alone: on the periodic boundaries of the cell, a vertex has one degree of
// freedom but different coordinates in the elements of the two sides, its periodic copies.
class PeriodicContinuation
{
private:
  const mfem::ParFiniteElementSpace &h1_fespace;

  // A number for each local degree of freedom, the same for that of all periodic copies of
  // a vertex on all processes.
  mfem::Vector id;

public:
  PeriodicContinuation(const mfem::ParFiniteElementSpace &h1_fespace);

  // The directions of the translations between periodic copies of the vertices of a
  // boundary, as an orthonormal basis. A boundary which goes through the cell connects such
  // copies and continues from cell to cell. The last ones are also in `cut` if the boundary
  // has copies without connecting them: it is cut into separate parts, which only meet
  // across the side of the cell. A boundary which only touches one side has no copies.
  struct Directions
  {
    std::vector<mfem::Vector> all, cut;
  };
  Directions GetDirections(const mfem::Array<int> &attr_list) const;  // Collective

  // Warn about boundaries (of the given kind, with their indices) which are cut in a
  // direction in which the Floquet wave vector has a component, if there are any.
  static void WarnCut(std::string_view kind, const std::vector<int> &indices);
};

}  // namespace palace

#endif  // PALACE_MODELS_FLOQUET_PHASE_HPP
