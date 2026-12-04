// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_DAVIDSON_HPP
#define PALACE_LINALG_DAVIDSON_HPP

#include <complex>
#include <functional>
#include <memory>
#include <vector>
#include <Eigen/Dense>
#include <mpi.h>
#include "linalg/eps.hpp"
#include "linalg/ksp.hpp"
#include "linalg/operator.hpp"
#include "linalg/vector.hpp"

namespace palace
{

//
// Eigenvalue solver (experimental) for K x = μ M x or (K + λ C + λ² M) x = 0 and the
// eigenvalues next to a target, without accurate linear solves: a Davidson iteration with
// the preconditioner of the shifted operator T(σ).
// - The search space V (orthonormal) is expanded by the preconditioned residual
//   t = B T(θ) x of one Ritz pair (θ, x) which is not accepted yet, with B one cycle of the
//   preconditioner. The Ritz pairs are those of the projected problem Vᴴ T(θ) V y = 0,
//   x = V y. Only V is stored: the residual is computed with the operators (and θ is the
//   root of xᴴ T(θ) x, the Ritz value without the rounding errors of the projection).
// - The candidates are the Ritz pairs on the side of the target and, if they last (they
//   continue a Ritz vector of the previous projected solve), those just on the other side
//   (see Candidate); the wanted pairs are the nearest candidates, as many as eigenpairs are
//   missing. The pair worked on is the one worked on in the previous iteration, as long as
//   the projected problem has a Ritz vector which continues it (more than half of its
//   squared norm) and which is still wanted when only lasting pairs are counted: it is then
//   followed with the projected problem alone (inverse iteration; all the Ritz pairs are
//   computed only when a pair is accepted or lost, and at restarts). Otherwise it is the
//   nearest wanted pair which lasts, or the nearest. A Ritz pair which appears between the
//   target and the pair worked on is not tested before the latter is accepted: the
//   projection of an interior eigenvalue problem has many such pairs which are no
//   approximations of eigenpairs and do not last.
// - A Ritz pair is accepted when ‖B T(θ) x‖₂ <= tol ‖x‖₂. This is the convergence test of
//   shift-and-invert Krylov methods, ‖T(σ)⁻¹ T(θ) x‖₂ <= tol ‖x‖₂, with B for T(σ)⁻¹ (the
//   Euclidean norm of the residual itself is dominated by components to which eigenvalue
//   and eigenvector are not sensitive). The accepted vector is kept as it was tested, and
//   its eigenvalue is the root of the Rayleigh functional (which decides whether it is
//   inside the search region and returned). An accepted eigenpair is not accepted again.
//   The iteration ends when the wanted pairs are all accepted.
// - A Ritz pair with ‖B T(θ) x‖₂ > ‖x‖₂ is not an approximation of an eigenpair and is
//   passed over, unless it lasts and the number of accepted pairs is reached: the
//   iteration does not end with a lasting pair passed over.
// - No divergence-free projection is applied: the preconditioner corrects the gradient
//   components of the error as the others.
// Work per iteration besides the preconditioner cycle: two applications of each operator
// (to the Ritz vector and to the expansion vector, which give the residual and the new row
// and column of the projected matrices), four passes over the search space (two
// Gram-Schmidt sweeps, the second one computed together with the projections of the
// operator images and applied together with the linear combination of the next Ritz
// vector) and three global reductions. A restart recombines the search space in place and
// transforms the projected matrices; the Ritz vector worked on becomes the first basis
// vector, with the row and column of its operator images.
// When the iteration stops making progress (no smaller preconditioned residual during four
// times as many iterations as the dimension of the search space) or reaches the iteration
// limit (which counts the restarts, as for the Krylov solvers), the eigenvalue problem is
// handed over to the given Krylov solver, configured as it would be without this solver.
// The projection of operators which are not symmetric (Floquet periodic boundary
// conditions) needs their images of the search space, which are stored.
//
class DavidsonEigenSolver : public EigenvalueSolver
{
public:
  using Preconditioner = std::function<void(const ComplexVector &, ComplexVector &)>;

private:
  MPI_Comm comm;
  int print;

  // Solver the problem is handed over to (may be null), which receives every setting, and
  // whether its results are the ones returned.
  std::unique_ptr<EigenvalueSolver> krylov;
  bool use_krylov = false;

  // Essential dofs, solver for the shifted operator whose preconditioner corrects the
  // residuals (or the preconditioner itself), matrix of the eigenvector normalization (not
  // owned), and whether the operators are (complex) symmetric.
  const mfem::Array<int> &dbc_tdof_list;
  ComplexKspSolver *opInv = nullptr;
  Preconditioner pc;
  const Operator *opB = nullptr;
  bool symmetric = true;

  // Terms of T(l) = Σₖ cₖ(l) Aₖ: K, M with c = (1, -l), or K, C, M with c = (1, l, l²).
  // For each: the operator, whether it is applied by its real and imaginary parts (a
  // symmetric operator which is not real: with p = Aᵣ z and q = Aᵢ z, A z = p + i q and
  // Aᴴ z = p - i q, so that a row of the projected matrix costs no second application),
  // the projected matrix, the images of the search space (only for operators which are
  // not symmetric), and the images (p, q) of the Ritz vector and of the expansion vector.
  struct Term
  {
    const ComplexOperator *A = nullptr;
    bool split = false;
    Eigen::MatrixXcd H;
    std::vector<ComplexVector> AV;
    ComplexVector xp, xq, tp, tq;
  };
  std::vector<Term> terms;
  bool quadratic = false, one_prolongation = false;

  // Called with a new shift (angular frequency) to set up the solver for the shifted
  // operator again (optional), and the time of the last setup.
  std::function<void(double)> reshift;
  double setup_time = 0.0;

  // Number of requested eigenpairs, maximum dimension of the search space, maximum number
  // of restarts, tolerance, shift, target and minimum quality factor of the search.
  int nev = 1, max_size = 0, max_it = 0;
  double tol = 1.0e-6, q_min = 0.0;
  std::complex<double> sigma = 0.0, tau = 0.0;

  // Parameters (experimental, from the environment): fraction of the search space, without
  // the accepted vectors, kept by a restart, ‖B T(θ) x‖₂ / ‖x‖₂ above which a Ritz pair is
  // passed over (1: the correction is as large as the vector), iterations without progress
  // (as a multiple of the search space dimension) before the hand-over, whether the shift
  // is updated, and whether the pair worked on is tracked (0: always the nearest).
  int shift_mode = 0, track_mode = 1, keep_rule = 1, debug = 0, side_test = 1,
      look_ahead = 1, certify = 1;
  double keep = 0.5, skip_tol = 1.0, stall = 4.0;

  // Search space, the expansion vector which is not orthogonalized and appended yet (with
  // the coefficients of the last Gram-Schmidt sweep and its norm after it), Ritz values
  // and vectors (coefficients in the search space with the pending vector), sorted by
  // distance to the target on its side, and those of the previous iteration.
  std::vector<ComplexVector> V;
  ComplexVector t_pend;
  Eigen::VectorXcd h_pend;
  double nu_pend = 0.0;
  bool pending = false;
  int m = 0;
  std::vector<std::complex<double>> ritz;
  Eigen::MatrixXcd Y, Y_prev;
  std::vector<bool> is_accepted;

  // Accepted eigenpairs: vector, coefficients in V, eigenvalue, residual norm.
  struct Accepted
  {
    ComplexVector x;
    Eigen::VectorXcd y;
    std::complex<double> l;
    double res;
  };
  std::vector<Accepted> accepted;

  // Extra vectors for the initial search space.
  std::vector<ComplexVector> init;

  // Results: eigenvalues, eigenvectors, residual norms and eigenvector scalings.
  std::vector<std::complex<double>> eig;
  std::vector<ComplexVector> X;
  std::vector<double> res, xscale;
  int num_its = 0, num_cycles = 0, num_restarts = 0, num_setups = 0;
  mutable double normK = 0.0, normC = 0.0, normM = 0.0;

  // Diagnostics: time and count (operator applications, vectors streamed, calls) per phase
  // of the solve and kind of work, as seen by the root process.
  enum Phase
  {
    START,
    ITER,
    RESTART,
    ACCEPT,
    NUM_PHASE
  };
  enum Kind
  {
    PC,
    OP_K,
    OP_C,
    OP_M,
    COMBINE,
    DOTS,
    SUBTRACT,
    TRANSFORM,
    OTHER,
    DENSE,
    NUM_KIND
  };
  mutable double tally_time[NUM_PHASE][NUM_KIND] = {};
  mutable long tally_count[NUM_PHASE][NUM_KIND] = {};
  mutable int phase = START, num_reorth = 0, num_side = 0, num_look = 0;
  struct Tick
  {
    double &t, t0;
    Tick(double &t) : t(t), t0(MPI_Wtime()) {}
    ~Tick() { t += MPI_Wtime() - t0; }
  };
  Tick Tally(Kind kind, long n = 1) const
  {
    tally_count[phase][kind] += n;
    return Tick(tally_time[phase][kind]);
  }
  void PrintTally(double time) const;

  // Coefficients of the Ritz vector worked on (empty if none), norm of the last Ritz
  // vector, and workspace.
  Eigen::VectorXcd y_track;
  double x_norm = 1.0;

  // Look-ahead: distance from the shift in the complex plane up to which the eigenpairs on
  // the side of the target are resolved (that of the resolved pair beyond the returned
  // ones), and the residual of the last test.
  double rho_look = 0.0, res_last = 0.0;
  std::vector<std::complex<double>> h_start, dots;
  ComplexVector x_conj;

  // Whether l is on the side of the target where eigenvalues are searched, and whether it
  // is inside the search region (which also bounds the quality factor).
  bool BeyondTarget(std::complex<double> l) const;
  bool InRegion(std::complex<double> l) const;

  // Whether a Ritz pair with the Ritz value l is a candidate for the eigenpairs searched:
  // on the side of the target, or on the other side with at least half of the square of the
  // target frequency. The Ritz value of a vector which is, for at least half of its squared
  // norm, an eigenvector beyond the target with components of lower frequencies (the
  // gradients have frequency zero) is not lower than that; such a pair is not improved
  // unless it is worked on, and the eigenvalue of an eigenpair accepted from it decides
  // whether it is returned.
  bool Candidate(std::complex<double> l) const;

  // Whether l is inside the quality factor bounds of the search region.
  bool InQualityRegion(std::complex<double> l) const;
  double Distance(std::complex<double> l) const;

  // Coefficient of term k in T(l).
  std::complex<double> Coefficient(int k, std::complex<double> l) const;

  // Root of Σₖ cₖ(l) aₖ nearest to l, for the term values a.
  std::complex<double> Root(const std::complex<double> *a, std::complex<double> l) const;

  // Images (p, q) of z for term k.
  void Apply(int k, const ComplexVector &z, ComplexVector &p, ComplexVector &q) const;

  // Images of z for all the terms, into those of the Ritz vector or of the expansion
  // vector: with one prolongation of z when the operators are ComplexParOperator objects
  // on the same space which are applied by their real and imaginary parts.
  void ApplyAll(const ComplexVector &z, bool ritz);

  // The preconditioner.
  void Precondition(const ComplexVector &r, ComplexVector &t) const;

  // Images of the Ritz vector x, and r = T(l) x for the root l of xᴴ T(l) x nearest to the
  // given one, which is returned.
  std::complex<double> Residual(std::complex<double> l, const ComplexVector &x,
                                ComplexVector &r);

  // r = T(l) x from the images of x.
  void Assemble(std::complex<double> l, ComplexVector &r) const;

  // Root of the Rayleigh functional of x nearest to l (from the images of x).
  std::complex<double> RayleighFunctional(std::complex<double> l, const ComplexVector &x);

  // First Gram-Schmidt sweep for the expansion vector t: its coefficients in V are stored.
  // Returns the norm of t.
  double StartExpansion(ComplexVector &t);

  // Orthogonalize t (after StartExpansion) against the search space, apply the operators to
  // it and compute its row and column of the projected matrices: t becomes the pending
  // vector (and its content is undefined afterwards). Returns false if t is linearly
  // dependent.
  bool Expand(ComplexVector &t, double norm);

  // Append the pending vector to the search space and, if y is given, compute x = V y
  // (coefficients for the search space with the pending vector).
  void Finish(const std::complex<double> *y = nullptr, ComplexVector *x = nullptr);

  // Compute and sort the Ritz pairs of the search space, and mark those of the accepted
  // vectors.
  void SolveProjected();
  void MarkAccepted();

  // Ritz pair of the search space which continues the given one (coefficients of a
  // smaller search space, or of this one): true if found.
  bool FollowProjected(std::complex<double> &l, Eigen::VectorXcd &y);

  // Norm of the component of the unit vector y / ‖y‖ (coefficients in the search space)
  // which is orthogonal to the accepted vectors.
  double OutsideAccepted(const Eigen::VectorXcd &y) const;

  // Restart: reduce the search space to the vector x with coefficients y_first (if given;
  // the images of x are current), the accepted vectors and the Ritz vectors nearest to the
  // target. The coefficients of the first Gram-Schmidt sweep are transformed.
  void Restart(const Eigen::VectorXcd *y_first, const ComplexVector &x);

  // The returned set as it would be now (the nev accepted eigenpairs nearest to the target
  // inside the search region; false if there are fewer): its largest distance to the
  // target as the pairs are ordered (dist), and to the shift in the complex plane (rho),
  // which is the order in which the iteration resolves eigenpairs (that of the
  // amplification 1 / |λ - σ| of the shifted and inverted operator).
  bool ReturnedSet(double &dist, double &rho) const;

  // Checks of the accepted eigenpairs perm which are about to be returned, with the
  // workspace vectors r and t. Returns the reason of a failure, or null.
  const char *Certify(const std::vector<int> &perm, ComplexVector &r, ComplexVector &t);

  // The backward error which the tolerance tol_eig allows for an eigenpair with the
  // eigenvalue l: twice the tolerance, times |l - σ| / |σ| for an eigenvalue farther from
  // the shift than the shift from the origin (the bound of the Krylov solver for the
  // eigenpairs of its solves with a relaxed linear solver tolerance: the residual of the
  // shifted and inverted problem, which both solvers test, enters the residual of the
  // eigenpair amplified by about that).
  double AllowedBackwardError(std::complex<double> l, double tol_eig) const;

  // Hand the problem over to the Krylov solver (num_acc: number of accepted eigenpairs for
  // the message, if they are not stored any more). Returns its number of eigenpairs.
  int HandOver(const char *reason, int num_acc = -1);

public:
  DavidsonEigenSolver(MPI_Comm comm, int print, std::unique_ptr<EigenvalueSolver> &&krylov,
                      const mfem::Array<int> &dbc_tdof_list);

  using EigenvalueSolver::SetOperators;
  void SetOperators(const ComplexOperator &K, const ComplexOperator &M,
                    ScaleType type) override;
  void SetOperators(const ComplexOperator &K, const ComplexOperator &C,
                    const ComplexOperator &M, ScaleType type) override;

  // The solver for the shifted operator: only its preconditioner is applied here.
  void SetLinearSolver(ComplexKspSolver &ksp) override;

  // A preconditioner for the shifted operator, used instead of the one of the linear
  // solver.
  void SetPreconditioner(Preconditioner f) { pc = std::move(f); }

  // Whether the operators are (complex) symmetric (the default; not with Floquet periodic
  // boundary conditions).
  void SetSymmetric(bool sym) { symmetric = sym; }

  // Function which sets up the linear solver for a new shift (angular frequency; it calls
  // SetShiftInvert and SetLinearSolver again), and the time of the setup already done. Used
  // only when requested (experimental, PALACE_EIGC_SHIFT=1).
  void SetShiftUpdate(std::function<void(double)> f, double time)
  {
    reshift = std::move(f);
    setup_time = time;
  }

  // Tolerance of the acceptance test, if not the one given to the Krylov solver (after
  // SetTol).
  void SetAcceptanceTol(double tol_) { tol = tol_; }

  // Whether the Ritz pair worked on is followed from one iteration to the next (the
  // default), or the nearest to the target is taken in every iteration.
  void SetTracking(bool track) { track_mode = track; }

  // Whether the iteration goes on, once the requested eigenpairs are accepted, until an
  // eigenpair beyond them is resolved (the default), and whether the returned set is
  // checked before it is returned (the default).
  void SetLookAhead(bool look) { look_ahead = look; }
  void SetCertification(bool check) { certify = check; }

  // Add a vector to the initial search space.
  void AddInitialVector(const ComplexVector &v) { init.push_back(v); }

  // Number of preconditioner applications of the last solve, and whether the problem was
  // handed over to the Krylov solver.
  int GetNumCycles() const { return num_cycles; }
  bool HandedOver() const { return use_krylov; }

  // Settings, also passed to the Krylov solver.
  void SetDivFreeProjector(const DivFreeSolver<ComplexVector> &divfree) override;
  void SetBMat(const Operator &B) override;
  double GetScalingGamma() const override;
  double GetScalingDelta() const override;
  void SetNumModes(int num_eig, int num_vec = 0) override;
  void SetTol(double tol_) override;
  void SetMaxIter(int max_it_) override;
  void SetWhichEigenpairs(WhichType type) override;
  void SetShiftInvert(std::complex<double> s, bool precond = false) override;
  bool SupportsTarget() const override { return !krylov || krylov->SupportsTarget(); }
  void SetTarget(std::complex<double> t) override;
  void ResetInitialSpace() override;
  void SetInitialSpace(const ComplexVector &v) override;
  void SetInitialSpaceBlocks(const ComplexVector &v,
                             const ComplexVector &v_lambda) override;
  void SetLinearSolverRelaxation(double c) override;
  void SetFirstCycleLinearSolverTol(double tol_) override;
  void SetWarmStart(bool warm) override;
  void SetConvergenceCheckInterval(int k) override;
  void SetEigenvalueEstimates(const std::vector<std::complex<double>> &lambda) override;
  void SetMinQualityFactor(double q) override;

  int GetNumIterations() const override;
  int Solve() override;
  std::complex<double> GetEigenvalue(int i) const override;
  void GetEigenvector(int i, ComplexVector &x) const override;
  double GetError(int i, ErrorType type) const override;
  void RescaleEigenvectors(int num_eig) override;
};

}  // namespace palace

#endif  // PALACE_LINALG_DAVIDSON_HPP
