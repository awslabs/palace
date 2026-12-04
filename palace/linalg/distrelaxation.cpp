// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "distrelaxation.hpp"

#include <mfem.hpp>
#include "linalg/chebyshev.hpp"
#include "linalg/rap.hpp"
#include "utils/perfstats.hpp"

namespace palace
{

template <OperatorType OperType>
DistRelaxationSmoother<OperType>::DistRelaxationSmoother(
    MPI_Comm comm, const Operator &G, int smooth_it, int cheby_smooth_it, int cheby_order,
    double cheby_sf_max, double cheby_sf_min, bool cheby_4th_kind, int cheby_max_order,
    int cheby_order_aux)
  : Solver<OperType>(), pc_it(smooth_it), G(&G), A(nullptr), A_G(nullptr),
    dbc_tdof_list_G(nullptr), order_aux(cheby_order_aux)
{
  // Initialize smoothers. Unless given its own order, the auxiliary space smoother uses the
  // order chosen for the primary space.
  const int order_G = (order_aux > 0) ? order_aux : cheby_order;
  if (cheby_4th_kind)
  {
    B = std::make_unique<ChebyshevSmoother<OperType>>(comm, cheby_smooth_it, cheby_order,
                                                      cheby_sf_max, cheby_max_order);
    B_G = std::make_unique<ChebyshevSmoother<OperType>>(comm, cheby_smooth_it, order_G,
                                                        cheby_sf_max);
  }
  else
  {
    B = std::make_unique<ChebyshevSmoother1stKind<OperType>>(
        comm, cheby_smooth_it, cheby_order, cheby_sf_max, cheby_sf_min);
    B_G = std::make_unique<ChebyshevSmoother1stKind<OperType>>(
        comm, cheby_smooth_it, order_G, cheby_sf_max, cheby_sf_min);
  }
  B_G->SetInitialGuess(false);
}

template <OperatorType OperType>
void DistRelaxationSmoother<OperType>::SetOperators(const OperType &op,
                                                    const OperType &op_G)
{
  using ParOperType = std::conditional_t<std::is_same_v<OperType, ComplexOperator>,
                                         ComplexParOperator, ParOperator>;

  MFEM_VERIFY(op.Height() == G->Height() && op.Width() == G->Height() &&
                  op_G.Height() == G->Width() && op_G.Width() == G->Width(),
              "Invalid operator sizes for DistRelaxationSmoother!");
  A = &op;
  A_G = &op_G;
  x_G.SetSize(op_G.Height());
  y_G.SetSize(op_G.Height());
  r_G.SetSize(op_G.Height());
  x_G.UseDevice(true);
  y_G.UseDevice(true);
  r_G.UseDevice(true);

  const auto *PtAP_G = dynamic_cast<const ParOperType *>(&op_G);
  MFEM_VERIFY(PtAP_G,
              "ChebyshevSmoother requires a ParOperator or ComplexParOperator operator!");
  dbc_tdof_list_G = PtAP_G->GetEssentialTrueDofs();

  // Set up smoothers for A and A_G.
  B->SetOperator(op);
  const auto *cheby = dynamic_cast<const ChebyshevSmoother<OperType> *>(B.get());
  if (cheby && order_aux <= 0)
  {
    static_cast<ChebyshevSmoother<OperType> &>(*B_G).SetOrder(cheby->GetOrder());
  }
  B_G->SetOperator(op_G);

  this->height = op.Height();
  this->width = op.Width();
}

namespace
{

inline void RealAddMult(const Operator &op, const Vector &x, Vector &y)
{
  op.AddMult(x, y, 1.0);
}

inline void RealAddMult(const Operator &op, const ComplexVector &x, ComplexVector &y)
{
  op.AddMult(x.Real(), y.Real(), 1.0);
  op.AddMult(x.Imag(), y.Imag(), 1.0);
}

inline void RealMultTranspose(const Operator &op, const Vector &x, Vector &y)
{
  op.MultTranspose(x, y);
}

inline void RealMultTranspose(const Operator &op, const ComplexVector &x, ComplexVector &y)
{
  op.MultTranspose(x.Real(), y.Real());
  op.MultTranspose(x.Imag(), y.Imag());
}

}  // namespace

template <OperatorType OperType>
void DistRelaxationSmoother<OperType>::SetPerfTallies(const std::string &prefix,
                                                      Timer::Index parent)
{
  perf_main = perf::RegisterTally(prefix + "/Main", parent);
  perf_aux = perf::RegisterTally(prefix + "/Aux", parent);
  perf_res = perf::RegisterTally(prefix + "/Residual", parent);
  perf_gt = perf::RegisterTally(prefix + "/GT", parent);
  perf_g = perf::RegisterTally(prefix + "/G", parent);
  B->SetPerfTallies(prefix + "/Main", parent);
  B_G->SetPerfTallies(prefix + "/Aux", parent);
}

template <OperatorType OperType>
void DistRelaxationSmoother<OperType>::Mult2(const VecType &x, VecType &y, VecType &r) const
{
  // Apply smoother.
  for (int it = 0; it < pc_it; it++)
  {
    // y = y + B (x - A y)
    B->SetInitialGuess(this->initial_guess || it > 0);
    {
      perf::ScopedTally t(perf_main);
      B->Mult2(x, y, r);
    }

    // y = y + G B_G Gᵀ (x - A y)
    {
      perf::ScopedTally t(perf_res);
      A->Mult(y, r);
      linalg::AXPBY(1.0, x, -1.0, r);
    }
    {
      perf::ScopedTally t(perf_gt);
      RealMultTranspose(*G, r, x_G);
      if (dbc_tdof_list_G)
      {
        linalg::SetSubVector(x_G, *dbc_tdof_list_G, 0.0);
      }
    }
    {
      perf::ScopedTally t(perf_aux);
      B_G->Mult2(x_G, y_G, r_G);
    }
    perf::ScopedTally t(perf_g);
    RealAddMult(*G, y_G, y);
  }
}

template <OperatorType OperType>
void DistRelaxationSmoother<OperType>::MultTranspose2(const VecType &x, VecType &y,
                                                      VecType &r) const
{
  // Apply transpose.
  B->SetInitialGuess(true);
  for (int it = 0; it < pc_it; it++)
  {
    // y = y + G B_Gᵀ Gᵀ (x - A y)
    if (this->initial_guess || it > 0)
    {
      {
        perf::ScopedTally t(perf_res);
        A->Mult(y, r);
        linalg::AXPBY(1.0, x, -1.0, r);
      }
      perf::ScopedTally t(perf_gt);
      RealMultTranspose(*G, r, x_G);
    }
    else
    {
      y = 0.0;
      perf::ScopedTally t(perf_gt);
      RealMultTranspose(*G, x, x_G);
    }
    if (dbc_tdof_list_G)
    {
      linalg::SetSubVector(x_G, *dbc_tdof_list_G, 0.0);
    }
    {
      perf::ScopedTally t(perf_aux);
      B_G->MultTranspose2(x_G, y_G, r_G);
    }
    {
      perf::ScopedTally t(perf_g);
      RealAddMult(*G, y_G, y);
    }

    // y = y + Bᵀ (x - A y)
    perf::ScopedTally t(perf_main);
    B->MultTranspose2(x, y, r);
  }
}

template class DistRelaxationSmoother<Operator>;
template class DistRelaxationSmoother<ComplexOperator>;

}  // namespace palace
