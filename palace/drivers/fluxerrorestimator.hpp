// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_DRIVERS_FLUX_ERROR_ESTIMATOR_HPP
#define PALACE_DRIVERS_FLUX_ERROR_ESTIMATOR_HPP

#include <memory>
#include <optional>
#include <type_traits>
#include "linalg/errorestimator.hpp"
#include "models/spaceoperator.hpp"
#include "utils/iodata.hpp"

namespace palace
{

// Flux error estimator for the problem dimension: boundary mode estimator in 2D, time
// dependent (3D) estimator otherwise.
template <typename VecType>
class FluxErrorEstimator
{
  static_assert(std::is_same_v<VecType, Vector> || std::is_same_v<VecType, ComplexVector>,
                "FluxErrorEstimator can only be defined for VecType = Vector or "
                "ComplexVector!");

  std::unique_ptr<TimeDependentFluxErrorEstimator<VecType>> estimator_3d;
  std::unique_ptr<BoundaryModeFluxErrorEstimator<VecType>> estimator_2d;

public:
  FluxErrorEstimator(SpaceOperator &space_op, const IoData &iodata)
  {
    const bool is_2d = (space_op.GetNDSpace().Dimension() < 3);
    if (is_2d)
    {
      estimator_2d = std::make_unique<BoundaryModeFluxErrorEstimator<VecType>>(
          space_op.GetMaterialOp(), space_op.GetNDSpaces(), space_op.GetRTSpaces(),
          space_op.GetCurlSpace(), space_op.GetH1Spaces(),
          iodata.solver.linear.estimator_tol, iodata.solver.linear.estimator_max_it, 0,
          iodata.solver.linear.estimator_mg, iodata.boundaries.GetSheetAttributes());
    }
    else
    {
      estimator_3d = std::make_unique<TimeDependentFluxErrorEstimator<VecType>>(
          space_op.GetMaterialOp(), space_op.GetNDSpaces(), space_op.GetRTSpaces(),
          iodata.solver.linear.estimator_tol, iodata.solver.linear.estimator_max_it, 0,
          iodata.solver.linear.estimator_mg, iodata.boundaries.GetSheetAttributes());
    }
  }

  // Real (transient) fields only; complex fields require their frequency, below.
  void AddErrorIndicator(const VecType &E, const VecType &B, double Et,
                         ErrorIndicator &indicator) const
    requires(!std::is_same_v<VecType, ComplexVector>)
  {
    if (estimator_2d)
    {
      estimator_2d->AddErrorIndicator(E, B, Et, indicator);
    }
    else
    {
      estimator_3d->AddErrorIndicator(E, B, Et, indicator);
    }
  }

  // The same for complex fields at their required real angular frequency ω. Et is empty
  // without a total field energy; the estimator then uses a numerical flux norm.
  void AddErrorIndicator(const VecType &E, const VecType &B, std::optional<double> Et,
                         double omega, ErrorIndicator &indicator) const
    requires std::is_same_v<VecType, ComplexVector>
  {
    if (estimator_2d)
    {
      estimator_2d->AddErrorIndicator(E, B, Et, omega, indicator);
    }
    else
    {
      estimator_3d->AddErrorIndicator(E, B, Et, omega, indicator);
    }
  }

  // As above, with the electric flux D already recovered by RecoverElectricFlux for the
  // interface postprocessing of the same field E (not recovered a second time).
  void AddErrorIndicator(const VecType &E, const VecType &B, const VecType &D,
                         std::optional<double> Et, ErrorIndicator &indicator) const
  {
    if (estimator_2d)
    {
      estimator_2d->AddErrorIndicator(E, B, D, Et, indicator);
    }
    else
    {
      estimator_3d->AddErrorIndicator(E, B, D, Et, indicator);
    }
  }

  // Recovers the electric flux D of the field E (the FluxRecovery interface
  // postprocessing; PostOperator::SetRecoveredElectricFlux).
  void RecoverElectricFlux(const VecType &E, VecType &D) const
  {
    if (estimator_2d)
    {
      estimator_2d->RecoverElectricFlux(E, D);
    }
    else
    {
      estimator_3d->RecoverElectricFlux(E, D);
    }
  }

  // The space of the recovered electric flux D (broken across the sheet attributes when
  // the mesh has interior faces there): D vectors are sized by it.
  const FiniteElementSpace &GetElectricFluxSpace() const
  {
    return estimator_2d ? estimator_2d->GetElectricFluxSpace()
                        : estimator_3d->GetElectricFluxSpace();
  }

  // The same for a total-field/scattered-field solution, with the total and the scattered
  // fields (see TimeDependentFluxErrorEstimator). Driven problems are 3D.
  void AddErrorIndicator(const VecType &E_t, const VecType &B_t, const VecType &E_s,
                         const VecType &B_s, const mfem::Array<int> &tf_attr_marker,
                         double omega, ErrorIndicator &indicator) const
    requires std::is_same_v<VecType, ComplexVector>
  {
    MFEM_VERIFY(estimator_3d, "The error estimator of plane wave excitations requires a "
                              "3D problem!");
    estimator_3d->AddErrorIndicator(E_t, B_t, E_s, B_s, tf_attr_marker, omega, indicator);
  }
};

}  // namespace palace

#endif  // PALACE_DRIVERS_FLUX_ERROR_ESTIMATOR_HPP
