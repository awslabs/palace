// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_DIST_RELAXATION_SMOOTHER_HPP
#define PALACE_LINALG_DIST_RELAXATION_SMOOTHER_HPP

#include <memory>
#include <vector>
#include "linalg/operator.hpp"
#include "linalg/solver.hpp"
#include "linalg/vector.hpp"

namespace mfem
{

template <typename T>
class Array;

}  // namespace mfem

namespace palace
{

//
// Hiptmair distributive relaxation smoother applying smoothers to both the operator in the
// primary space as well as its projection into an auxiliary space.
// Reference: Hiptmair, Multigrid method for Maxwell's equations, SIAM J. Numer. Anal.
//            (1998).
//
// The auxiliary space correction acts along the kernel of the curl. For the shifted curl
// (∇ - ik) × of the periodic field with a Floquet wave vector k, these are the gradients
// (∇ - ik) φ instead of ∇φ. Their discrete counterpart is G - i s Π (see SetGradientShift).
//
template <OperatorType OperType>
class DistRelaxationSmoother : public Solver<OperType>
{
  using VecType = typename Solver<OperType>::VecType;

private:
  // Number of smoother iterations.
  const int pc_it;

  // Discrete gradient matrix, and the optional interpolation Π and scale s of its shift
  // G - i s Π, for complex-valued operators (not owned).
  const Operator *G, *G_shift;
  double shift_scale;

  // System matrix and its projection GᵀAG (not owned).
  const OperType *A, *A_G;
  const mfem::Array<int> *dbc_tdof_list_G;

  // Point smoother objects for each matrix.
  mutable std::unique_ptr<Solver<OperType>> B;
  std::unique_ptr<Solver<OperType>> B_G;

  // Temporary vectors for smoother application.
  mutable VecType x_G, y_G, r_G, r;

  // Apply the discrete gradient (with its shift): x_G = Gᴴ r and y = y + G y_G.
  void RestrictToAuxiliary(const VecType &r, VecType &x_G) const;
  void AddFromAuxiliary(const VecType &y_G, VecType &y) const;

public:
  DistRelaxationSmoother(MPI_Comm comm, const Operator &G, int smooth_it,
                         int cheby_smooth_it, int cheby_order, double cheby_sf_max,
                         double cheby_sf_min, bool cheby_4th_kind);

  void SetOperator(const OperType &op) override
  {
    MFEM_ABORT("SetOperator with a single operator is not implemented for "
               "DistRelaxationSmoother, use the two argument signature instead!");
  }

  void SetOperators(const OperType &op, const OperType &op_G);

  // Set the shift of the discrete gradient (none for a null Π).
  void SetGradientShift(const Operator *Pi, double scale);

  // Change the order of the Chebyshev smoothers of both spaces.
  void SetOrder(int cheby_order);

  // Set the local true DOFs of the primary and auxiliary spaces which are not updated by
  // the smoothers, used at the next call to SetOperators.
  void SetMasks(const std::vector<int> &tdofs, const std::vector<int> &tdofs_G);

  void Mult(const VecType &x, VecType &y) const override
  {
    if (r.Size() != y.Size())
    {
      r.SetSize(y.Size());
      r.UseDevice(true);
    }
    Mult2(x, y, r);
  }

  void MultTranspose(const VecType &x, VecType &y) const override
  {
    if (r.Size() != y.Size())
    {
      r.SetSize(y.Size());
      r.UseDevice(true);
    }
    MultTranspose2(x, y, r);
  }

  void Mult2(const VecType &x, VecType &y, VecType &r) const override;

  void MultTranspose2(const VecType &x, VecType &y, VecType &r) const override;

  // Mult2 is MultExceptLastAuxiliary2 followed by MultAuxiliary2, the auxiliary space
  // correction y = y + G B_G Gᵀ (x - A y) of the last smoother iteration.
  void MultExceptLastAuxiliary2(const VecType &x, VecType &y, VecType &r) const;

  void MultAuxiliary2(const VecType &x, VecType &y, VecType &r) const;
};

}  // namespace palace

#endif  // PALACE_LINALG_DIST_RELAXATION_SMOOTHER_HPP
