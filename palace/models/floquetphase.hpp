// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_FLOQUET_PHASE_HPP
#define PALACE_MODELS_FLOQUET_PHASE_HPP

#include <complex>
#include <memory>
#include <unordered_map>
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

// How a boundary goes on in the neighboring cells of the lattice, across the periodic
// boundaries of the cell (PeriodicContinuation).
struct UnfoldedBoundary
{
  // Orthonormal basis of the directions in which the boundary continues from cell to cell.
  std::vector<mfem::Vector> continued;

  // The lattice translations which join the parts of a boundary cut by the sides of the
  // cell, without their component in the directions above, by the numbers of the local
  // elements. Elements without a translation are left out.
  std::unordered_map<int, mfem::Vector> shifts;
};

// The Floquet phase of a port or source, if it has one. A port which continues in the
// neighboring cells of the lattice has their phase there already, so the part of k along
// the directions it continues in is left out. The parts of a port which is cut by the sides
// of the cell have the phase of the places where they are joined.
class FloquetPhase
{
private:
  const MaterialOperator *mat_op = nullptr;
  UnfoldedBoundary boundary;

public:
  FloquetPhase() = default;
  explicit FloquetPhase(const MaterialOperator &mat_op, UnfoldedBoundary boundary = {})
    : mat_op(&mat_op), boundary(std::move(boundary))
  {
  }

  // Whether there is a phase, and whether it changes with frequency.
  explicit operator bool() const { return mat_op != nullptr; }
  bool DependsOnFrequency() const;

  // The function exp(i k·(x + s)) for a wave vector k, with the translations s of the
  // elements, or 1 if k is empty. Refers to the phase it is from.
  struct Wave
  {
    mfem::Vector k;
    const std::unordered_map<int, mfem::Vector> *shifts = nullptr;

    explicit operator bool() const { return k.Size() > 0; }

    // At an integration point of an element, or at a point without a translation.
    std::complex<double> Eval(mfem::ElementTransformation &T,
                              const mfem::IntegrationPoint &ip) const;
    std::complex<double> Eval(const mfem::Vector &x) const;
  };

  // The wave at the given angular frequency, which is only used if k depends on it, with k
  // times the sign: 1 for a source of F and -1 for a projection. Empty without a phase.
  Wave GetWave(double omega, int sign = 1) const;
};

// Whether k has a component along any of the given unit vectors.
bool HasComponent(const mfem::Vector &k, const std::vector<mfem::Vector> &directions);

// The real or imaginary part of c times a wave times a real vector coefficient.
class FloquetPhaseCoefficient : public mfem::VectorCoefficient
{
private:
  const std::unique_ptr<mfem::VectorCoefficient> Q;
  const FloquetPhase::Wave wave;
  const std::complex<double> c;
  const bool imag;

public:
  FloquetPhaseCoefficient(std::unique_ptr<mfem::VectorCoefficient> &&Q,
                          const FloquetPhase::Wave &wave, std::complex<double> c, bool imag)
    : mfem::VectorCoefficient(Q->GetVDim()), Q(std::move(Q)), wave(wave), c(c), imag(imag)
  {
  }

  void Eval(mfem::Vector &V, mfem::ElementTransformation &T,
            const mfem::IntegrationPoint &ip) override;
};

// Finds how a port or source goes on in the neighboring cells, from the mesh alone: on the
// periodic boundaries of the cell, a vertex has one degree of freedom but different
// coordinates in the elements of the two sides, its periodic copies.
class PeriodicContinuation
{
private:
  const mfem::ParFiniteElementSpace &h1_fespace;

  // A number for each local degree of freedom, the same for that of all periodic copies of
  // a vertex on all processes.
  mfem::Vector id;

public:
  PeriodicContinuation(const mfem::ParFiniteElementSpace &h1_fespace);

  // Join the faces of a boundary at their common vertices, those at periodic copies of a
  // vertex by the translation between the copies. If this leads back to a face with another
  // translation, the boundary goes through the cell and continues in this direction.
  // Otherwise, it is cut into parts by the sides of the cell. The part with the lowest
  // corner (the lowest x, then y, then z) keeps its place, and the others are moved to it.
  // This is done for each connected part of the boundary by itself.
  UnfoldedBoundary Unfold(const mfem::Array<int> &attr_list) const;  // Collective
};

}  // namespace palace

#endif  // PALACE_MODELS_FLOQUET_PHASE_HPP
