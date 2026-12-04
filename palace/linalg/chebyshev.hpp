// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_CHEBYSHEV_SMOOTHER_HPP
#define PALACE_LINALG_CHEBYSHEV_SMOOTHER_HPP

#include <algorithm>
#include "linalg/operator.hpp"
#include "linalg/solver.hpp"
#include "linalg/vector.hpp"
#include "utils/perfstats.hpp"

namespace palace
{

//
// Matrix-free diagonally-scaled Chebyshev smoothing. This is largely the same as
// mfem::OperatorChebyshevSmoother allows a nonzero initial guess and uses alternative
// methods to estimate the largest eigenvalue. We use a smoother based on Chebyshev
// polynomials of the 4th-kind as proposed in recent work.
// Reference: Phillips and Fischer, Optimal Chebyshev smoothers and one-sided V-cycles,
//            arXiv:2210.03179v1 (2022).
//
// If a maximum polynomial order larger than the order is given, the order is raised to it
// at setup when the operator is nearly positive semi-definite. Higher orders reduce the
// iteration count for such operators but amplify the error components with negative
// eigenvalues of indefinite ones (for example K - ω² M at large ω h). The multigrid solver
// checks the raised orders against the whole cycle (see GeometricMultigridSolver).
//
// The operator is applied to the search directions of the polynomial recurrence through
// its single-precision approximation when it has one (see
// ParOperator::GetSinglePrecisionOperator): these applications tolerate a relative error
// of about 1e-7, which only perturbs the polynomial. The residuals of the iterate, which
// can have large components near the null space of the operator after a coarse grid
// correction (for example for the shifted operators of frequency domain problems), are
// computed with the operator itself, unless the caller provides the residual of the
// initial guess (see Solver::SetResidual). On request, the residual of the result is
// updated through one more application to the last search direction, and a pending
// correction of the initial guess is applied together with the first search direction.
// Both smoothers apply it in the same way.
//

// The operator for the applications to search directions: the single-precision
// approximation of a parallel operator when it has one, otherwise the operator itself.
const Operator &GetDirectionOperator(const Operator &op);
const ComplexOperator &GetDirectionOperator(const ComplexOperator &op);

template <OperatorType OperType>
class ChebyshevSmoother : public Solver<OperType>
{
  using VecType = typename Solver<OperType>::VecType;

private:
  // MPI communicator associated with the solver operator and vectors.
  MPI_Comm comm;

  // Number of smoother iterations, polynomial order, and range of the polynomial order.
  const int pc_it, min_order;
  int max_order, order;

  // System matrix (not owned), and the operator for the applications to the search
  // directions (A or its single-precision approximation).
  const OperType *A, *A_dir;

  // Inverse diagonal scaling of the operator (real-valued for now).
  VecType dinv;

  // Maximum operator eigenvalue for Chebyshev polynomial smoothing.
  double lambda_max, sf_max;

  // Measured indefiniteness of the operator and the start vector of its estimate (see
  // SetMaxOrder()).
  double rho = 0.0;
  Vector rho_start;

  // Dominant vector of the latest maximum eigenvalue estimate, from which the estimate for
  // the next operator starts.
  VecType lambda_vec;

  // Temporary vectors for smoother application.
  mutable VecType d, r, dz;

  // Performance tally id for the operator applications.
  int perf_op = -1;

public:
  ChebyshevSmoother(MPI_Comm comm, int smooth_it, int poly_order, double sf_max);

  // Let SetOperator choose the polynomial order between the one given at construction and
  // max_poly_order, from the measured indefiniteness ρ = -λₘᵢₙ / λₘₐₓ of the Jacobi-scaled
  // real part of the operator. On a positive definite operator with approximation constant
  // C, a V-cycle with smoothing steps of order k contracts the error by at most
  // C / (C + 4/3 k (k + 1)) (Lottes, 2023), so a higher order improves the cycle at most by
  // the ratio of the k (k + 1). On an indefinite operator, each of the two smoothing steps
  // of the cycle multiplies the error at the most negative eigenvalue by
  // Wₖ(1 + 2ρ) / (2k + 1) > 1, exponentially in k √ρ. The order is the largest for which
  // the square of the growth, relative to the order given at construction, stays below
  // the largest possible gain. The estimate of ρ (a Lanczos iteration) starts from the
  // given vector, which should be the same function on the mesh for every partition so
  // that the order does not depend on the number of processes.
  void SetMaxOrder(int max_poly_order, Vector &&start)
  {
    max_order = std::max(min_order, max_poly_order);
    rho_start = std::move(start);
  }

  // Set the polynomial order, for example to the order chosen by another smoother.
  void SetOrder(int poly_order) { order = poly_order; }

  void SetOperator(const OperType &op) override;

  void SetPerfTallies(const std::string &prefix, Timer::Index parent) override
  {
    perf_op = perf::RegisterTally(prefix + "/OpApply", parent);
  }

  int GetOrder() const { return order; }
  double GetIndefiniteness() const { return rho; }
  double GetMaxEigenvalue() const { return lambda_max; }
  bool UsesSinglePrecision() const { return A_dir != A; }
  const VecType &GetInverseDiagonal() const { return dinv; }

  bool UpdatesResidual() const override { return true; }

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

  void MultTranspose2(const VecType &x, VecType &y, VecType &r) const override
  {
    Mult2(x, y, r);  // Assumes operator symmetry
  }
};

//
// Matrix-free diagonally-scaled Chebyshev smoothing using standard 1st-kind Chebyshev
// polynomials.
// Reference: Adams et al., Parallel multigrid smoothing: polynomial versus Gauss–Seidel,
//            JCP (2003).
//
template <OperatorType OperType>
class ChebyshevSmoother1stKind : public Solver<OperType>
{
  using VecType = typename Solver<OperType>::VecType;

private:
  // MPI communicator associated with the solver operator and vectors.
  MPI_Comm comm;

  // Number of smoother iterations and polynomial order.
  const int pc_it, order;

  // System matrix (not owned), and the operator for the applications to the search
  // directions (A or its single-precision approximation).
  const OperType *A, *A_dir;

  // Inverse diagonal scaling of the operator (real-valued for now).
  VecType dinv;

  // Parameters depending on maximum and minimum operator eigenvalue estimates for Chebyshev
  // polynomial smoothing.
  double theta, delta, sf_max, sf_min;

  // Dominant vector of the latest maximum eigenvalue estimate, from which the estimate for
  // the next operator starts.
  VecType lambda_vec;

  // Temporary vectors for smoother application.
  mutable VecType d, r, dz;

  // Performance tally id for the operator applications.
  int perf_op = -1;

public:
  ChebyshevSmoother1stKind(MPI_Comm comm, int smooth_it, int poly_order, double sf_max,
                           double sf_min);

  void SetOperator(const OperType &op) override;

  void SetPerfTallies(const std::string &prefix, Timer::Index parent) override
  {
    perf_op = perf::RegisterTally(prefix + "/OpApply", parent);
  }
  int GetOrder() const { return order; }
  double GetMaxEigenvalue() const { return theta + delta; }
  bool UsesSinglePrecision() const { return A_dir != A; }
  const VecType &GetInverseDiagonal() const { return dinv; }

  bool UpdatesResidual() const override { return true; }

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

  void MultTranspose2(const VecType &x, VecType &y, VecType &r) const override
  {
    Mult2(x, y, r);  // Assumes operator symmetry
  }
};

}  // namespace palace

#endif  // PALACE_LINALG_CHEBYSHEV_SMOOTHER_HPP
