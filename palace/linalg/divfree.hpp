// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_DIV_FREE_HPP
#define PALACE_LINALG_DIV_FREE_HPP

#include <memory>
#include <vector>
#include "linalg/ksp.hpp"
#include "linalg/operator.hpp"
#include "linalg/vector.hpp"

namespace mfem
{

template <typename T>
class Array;

}  // namespace mfem

namespace palace
{

class FiniteElementSpaceHierarchy;
class FiniteElementSpace;
class MaterialOperator;
class MaterialPropertyCoefficient;

//
// This solver implements a projection onto a divergence-free space satisfying Gᵀ M x = 0,
// where G represents the discrete gradient matrix with columns spanning the nullspace of
// the curl-curl operator, and M the mass matrix of the problem, with the imaginary part of
// a loss tangent for complex vectors, for the potentials which are not zero on the given
// boundary true dofs. The divergence Gᵀ M x and the imaginary part of Gᵀ M G are applied
// with M, and the real part of Gᵀ M G is assembled from the permittivity of the material
// operator and the boundary coefficient fb: the result is a projection only if these are
// the real part of M on these potentials, as for SpaceOperator::GetMassMatrix and
// SpaceOperator::GetMassBdrCoefficient.
//
template <typename VecType>
class DivFreeSolver
{
  using OperType =
      std::conditional_t<std::is_same_v<VecType, ComplexVector>, ComplexOperator, Operator>;

private:
  // The mass matrix of the problem and the discrete gradient.
  const OperType *Mass;
  const Operator *Grad;

  // Operators on the potentials: Gᵀ M G for the real part of the permittivity on each level
  // of the hierarchy, which preconditions the solve, and, with an imaginary part of M,
  // Gᵀ M G on the finest level.
  std::unique_ptr<OperType> M, A;
  const mfem::Array<int> *bdr_tdof_list_M;

  // Optional storage for homogeneous Dirichlet boundary condition on a single true dof,
  // used when the input array of H1 boundary dofs is empty to prevent the Poisson operator
  // from being singular.
  std::vector<mfem::Array<int>> aux_tdof_lists;

  // Linear solver for the projected linear system (Gᵀ M G) y = x, preconditioned with the
  // real part.
  std::unique_ptr<BaseKspSolver<OperType>> ksp;

  // Counter id for the number of projections.
  int perf_projections;

  // Workspace objects for solver application.
  mutable VecType psi, rhs, My;

public:
  DivFreeSolver(const MaterialOperator &mat_op, const MaterialPropertyCoefficient &fb,
                FiniteElementSpace &nd_fespace, FiniteElementSpaceHierarchy &h1_fespaces,
                const std::vector<mfem::Array<int>> &h1_bdr_tdof_lists,
                const OperType &mass, double tol, int max_it, int print);

  // Given a vector of Nedelec dofs for an arbitrary vector field, compute the Nedelec dofs
  // of the irrotational portion of this vector field. The resulting vector will satisfy
  // ∇ x y = 0.
  void Mult(VecType &y) const;

  // Same, with relative tolerance tol for the solve instead of the one set at construction.
  void Mult(VecType &y, double tol) const;

  // Relative tolerance set at construction.
  double GetTol() const;

  void Mult(const VecType &x, VecType &y) const
  {
    y = x;
    Mult(y);
  }
};

}  // namespace palace

#endif  // PALACE_LINALG_DIV_FREE_HPP
