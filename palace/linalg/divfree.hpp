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

//
// This solver implements a projection onto a divergence-free space satisfying Gᵀ M x = 0,
// where G represents the discrete gradient matrix with columns spanning the nullspace of
// the curl-curl operator.
//
template <typename VecType>
class DivFreeSolver
{
  using OperType =
      std::conditional_t<std::is_same_v<VecType, ComplexVector>, ComplexOperator, Operator>;

private:
  // Operators for the divergence-free projection.
  std::unique_ptr<OperType> M;
  std::unique_ptr<Operator> WeakDiv;
  const Operator *Grad;
  const mfem::Array<int> *bdr_tdof_list_M;

  // Optional storage for homogeneous Dirichlet boundary condition on a single true dof,
  // used when the input array of H1 boundary dofs is empty to prevent the Poisson operator
  // from being singular.
  std::vector<mfem::Array<int>> aux_tdof_lists;

  // Linear solver for the projected linear system (Gᵀ M G) y = x.
  std::unique_ptr<BaseKspSolver<OperType>> ksp;

  // Counter id for the number of projections.
  int perf_projections;

  // Workspace objects for solver application.
  mutable VecType psi, rhs;

public:
  DivFreeSolver(const MaterialOperator &mat_op, FiniteElementSpace &nd_fespace,
                FiniteElementSpaceHierarchy &h1_fespaces,
                const std::vector<mfem::Array<int>> &h1_bdr_tdof_lists, double tol,
                int max_it, int print);

  // Given a vector of Nedelec dofs for an arbitrary vector field, compute the Nedelec dofs
  // of the irrotational portion of this vector field. The resulting vector will satisfy
  // ∇ x y = 0.
  void Mult(VecType &y) const;

  // Same, with relative tolerance tol for the solve instead of the one set at construction.
  void Mult(VecType &y, double tol) const;

  // Same, for the solution of a linear system whose right-hand side is divergence-free (or
  // a combination of such a solution with projected vectors), as in a shift-and-invert
  // eigensolver with a projected basis. Its divergence only comes from the error of the
  // linear solve, so a relative tolerance of 10⁻³ (or the one set at construction, if
  // larger) removes it to well below that error instead of to machine precision.
  void MultSolveOutput(VecType &y) const;

  void Mult(const VecType &x, VecType &y) const
  {
    y = x;
    Mult(y);
  }
};

}  // namespace palace

#endif  // PALACE_LINALG_DIV_FREE_HPP
