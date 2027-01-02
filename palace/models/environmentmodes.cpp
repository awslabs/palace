// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "environmentmodes.hpp"

#include <algorithm>
#include <cmath>
#include <memory>
#include <mfem.hpp>
#include "fem/substructure.hpp"
#include "linalg/ksp.hpp"
#include "linalg/rap.hpp"
#include "linalg/solver.hpp"
#include "models/spaceoperator.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"

#if defined(PALACE_WITH_SLEPC)
#include "linalg/slepc.hpp"
#endif

namespace palace
{

namespace
{

// The root of a λ² + b λ + c nearest to λ0 (a nonzero), by the roots' stable forms.
std::complex<double> NearestRoot(std::complex<double> a, std::complex<double> b,
                                 std::complex<double> c, std::complex<double> lambda0)
{
  const std::complex<double> d = std::sqrt(b * b - 4.0 * a * c);
  const std::complex<double> q =
      -0.5 * (b + ((std::real(std::conj(b) * d) >= 0.0) ? d : -d));
  const std::complex<double> r1 = q / a, r2 = (q != 0.0) ? c / q : r1;
  return (std::abs(r1 - lambda0) <= std::abs(r2 - lambda0)) ? r1 : r2;
}

// The inverse of the system with the held DOFs eliminated, rows and columns, which is the
// identity on them: the solve on the environment's interior, and the held entries passed
// through.
class HeldSolve : public Solver<ComplexOperator>
{
public:
  HeldSolve(const EnvironmentModes::InteriorSolve &solve, const mfem::Array<int> &held)
    : solve(solve), held(held)
  {
  }

  void SetOperator(const ComplexOperator &) override {}

  void Mult(const ComplexVector &x, ComplexVector &y) const override
  {
    const double t0 = MPI_Wtime();
    ComplexVector xi(x);
    double *xir = xi.Real().HostReadWrite(), *xii = xi.Imag().HostReadWrite();
    for (int i : held)
    {
      xir[i] = xii[i] = 0.0;
    }
    solve(xi, y);
    const double *xr = x.Real().HostRead(), *xm = x.Imag().HostRead();
    double *yr = y.Real().HostReadWrite(), *ym = y.Imag().HostReadWrite();
    for (int i : held)
    {
      yr[i] = xr[i];
      ym[i] = xm[i];
    }
    seconds += MPI_Wtime() - t0;
  }

  mutable double seconds = 0.0;

private:
  const EnvironmentModes::InteriorSolve &solve;
  const mfem::Array<int> &held;
};

// The bilinear form xᵀ y of two complex vectors, not conjugated. Collective.
std::complex<double> Pairing(MPI_Comm comm, const ComplexVector &x, const ComplexVector &y)
{
  const double *xr = x.Real().HostRead(), *xi = x.Imag().HostRead(),
               *yr = y.Real().HostRead(), *yi = y.Imag().HostRead();
  double s[2] = {0.0, 0.0};
  for (int i = 0; i < x.Size(); i++)
  {
    s[0] += xr[i] * yr[i] - xi[i] * yi[i];
    s[1] += xr[i] * yi[i] + xi[i] * yr[i];
  }
  Mpi::GlobalSum(2, s, comm);
  return {s[0], s[1]};
}

}  // namespace

bool EnvironmentModes::Quadratic(SpaceOperator &space_op,
                                 const SubstructureInterface &iface, double omega)
{
  auto A2 = space_op.GetExtraSystemMatrix<ComplexOperator>(omega, Operator::DIAG_ZERO);
  if (!A2)
  {
    return true;
  }
  MPI_Comm comm = space_op.GetComm();
  const int nt = space_op.GetNDSpace().GetTrueVSize();
  ComplexVector r(nt), y(nt);
  r.UseDevice(true);
  y.UseDevice(true);
  linalg::SetRandom(comm, r, 1);
  auto interior = [&iface, nt](ComplexVector &v)
  {
    double *vr = v.Real().HostReadWrite(), *vi = v.Imag().HostReadWrite();
    for (int i = 0; i < nt; i++)
    {
      if (!iface.env_int[i])
      {
        vr[i] = vi[i] = 0.0;
      }
    }
  };
  interior(r);
  A2->Mult(r, y);
  interior(y);
  return linalg::Norml2(comm, y) == 0.0;
}

std::vector<EnvironmentModes::Mode>
EnvironmentModes::Solve(SpaceOperator &space_op, const SubstructureInterface &iface,
                        const InteriorSolve &solve, double omega, const Options &opts,
                        const VectorFunction &vector, int num_vectors, Statistics *stats)
{
#if defined(PALACE_WITH_SLEPC)
  using namespace std::complex_literals;
  MPI_Comm comm = space_op.GetComm();
  const double t0 = MPI_Wtime();
  MFEM_VERIFY(Quadratic(space_op, iface, omega),
              "The environment's modes are those of a quadratic eigenvalue problem: its "
              "interior is to have no frequency-dependent terms, of wave ports or of "
              "second-order absorbing boundaries!");
  const int nt = space_op.GetNDSpace().GetTrueVSize();
  auto K = space_op.GetStiffnessMatrix<ComplexOperator>(Operator::DIAG_ONE);
  auto C = space_op.GetDampingMatrix<ComplexOperator>(Operator::DIAG_ZERO);
  auto M = space_op.GetMassMatrix<ComplexOperator>(Operator::DIAG_ZERO);
  MFEM_VERIFY(K && M, "The environment's modes need its stiffness and mass!");
  const bool quadratic = static_cast<bool>(C);

  // Every true DOF but those of the environment's interior held, for the eigensolve; the
  // problem's Dirichlet DOFs again, for the couplings to Γ.
  mfem::Array<int> held;
  for (int i = 0; i < nt; i++)
  {
    if (!iface.env_int[i])
    {
      held.Append(i);
    }
  }
  auto essential =
      [](ComplexOperator *op, const mfem::Array<int> &dofs, Operator::DiagonalPolicy policy)
  {
    if (op)
    {
      auto *par = dynamic_cast<ComplexParOperator *>(op);
      MFEM_VERIFY(par, "The environment's modes need parallel operators!");
      par->SetEssentialTrueDofs(dofs, policy);
    }
  };
  essential(K.get(), held, Operator::DIAG_ONE);
  essential(C.get(), held, Operator::DIAG_ZERO);
  essential(M.get(), held, Operator::DIAG_ZERO);
  auto A = space_op.GetSystemMatrix(1.0 + 0.0i, 1i * omega, -omega * omega + 0.0i, K.get(),
                                    C.get(), M.get());
  essential(A.get(), held, Operator::DIAG_ONE);

  // The quadratic problem in λ = iω with damping, else the linear one in μ = ω² (as the
  // eigenmode driver solves them), the shift-and-invert by the factorization at omega.
  std::unique_ptr<slepc::SlepcEigenvalueSolver> eigen;
  if (!quadratic)
  {
    eigen = std::make_unique<slepc::SlepcEPSSolver>(comm, opts.verbose);
    eigen->SetType(slepc::SlepcEigenvalueSolver::Type::KRYLOVSCHUR);
  }
  else
  {
    eigen = std::make_unique<slepc::SlepcPEPLinearSolver>(comm, opts.verbose);
    eigen->SetType(slepc::SlepcEigenvalueSolver::Type::KRYLOVSCHUR);
  }
  eigen->SetProblemType(slepc::SlepcEigenvalueSolver::ProblemType::GEN_NON_HERMITIAN);
  if (quadratic)
  {
    eigen->SetOperators(*K, *C, *M, EigenvalueSolver::ScaleType::NORM_2);
  }
  else
  {
    eigen->SetOperators(*K, *M, EigenvalueSolver::ScaleType::NORM_2);
  }
  eigen->SetNumModes(opts.num_modes, std::max(2 * opts.num_modes, opts.num_modes + 15));
  eigen->SetTol(opts.tol);
  eigen->SetMaxIter(opts.max_it);
  if (quadratic)
  {
    if (opts.min_q > 0.5)
    {
      eigen->SetMinQualityFactor(opts.min_q, opts.bottom);
    }
    if (opts.loose_q > 0.0)
    {
      eigen->SetLooseQualityFactor(opts.loose_q, opts.loose_ratio);
    }
    eigen->SetShiftInvert(1i * omega);
    eigen->SetWhichEigenpairs(EigenvalueSolver::WhichType::TARGET_MAGNITUDE);
  }
  else
  {
    eigen->SetShiftInvert(omega * omega);
    eigen->SetWhichEigenpairs(EigenvalueSolver::WhichType::TARGET_REAL);
  }
  config::LinearSolverData linear;
  linear.krylov_solver = KrylovSolver::FGMRES;
  linear.tol = std::min(1.0e-10, 1.0e-2 * opts.tol);
  linear.max_it = 20;
  linear.max_size = 20;
  linear.initial_guess = 0;  // each solve from zero, as the eigensolver's are unrelated
  auto pc = std::make_unique<HeldSolve>(solve, held);
  const HeldSolve *held_solve = pc.get();
  ComplexKspSolver ksp(linear, 0, comm, std::move(pc));
  ksp.SetOperators(*A, *A);
  eigen->SetLinearSolver(ksp);
  const int num_conv = eigen->Solve();

  // Each mode's eigenvector, its couplings to Γ and pairings, by the operators with the
  // problem's Dirichlet DOFs only (the eigenvector vanishes off the environment's
  // interior, so that the rows of Γ of K φ are K_ΓE φ).
  const auto &dbc = space_op.GetNDDbcTDofLists().back();
  essential(K.get(), dbc, Operator::DIAG_ONE);
  essential(C.get(), dbc, Operator::DIAG_ZERO);
  essential(M.get(), dbc, Operator::DIAG_ZERO);
  std::vector<Mode> modes(num_conv);
  std::vector<ComplexVector> phi(num_conv);
  for (int k = 0; k < num_conv; k++)
  {
    const std::complex<double> e = eigen->GetEigenvalue(k);
    modes[k].lambda = quadratic ? e : 1i * std::sqrt(e);
    phi[k].SetSize(nt);
    phi[k].UseDevice(true);
    eigen->GetEigenvector(k, phi[k]);
  }
  ComplexVector y(nt), z(nt), t(nt);
  y.UseDevice(true);
  z.UseDevice(true);
  t.UseDevice(true);
  // y = (2λM + C) x.
  auto derivative =
      [&](std::complex<double> lambda, const ComplexVector &x, ComplexVector &w)
  {
    M->Mult(x, w);
    w *= 2.0 * lambda;
    if (C)
    {
      C->Mult(x, z);
      w += z;
    }
  };
  // The eigenvectors of each repeated eigenvalue orthogonal in the bilinear form of the
  // derivative of the pencil there, by Gram-Schmidt, the vector of the largest self-pairing
  // first.
  std::vector<char> clustered(num_conv, 0);
  for (int k = 0; k < num_conv; k++)
  {
    std::vector<int> cluster;
    for (int l = k; l < num_conv && !clustered[k]; l++)
    {
      if (std::abs(modes[l].lambda - modes[k].lambda) <=
          kClusterTol * std::abs(modes[k].lambda))
      {
        cluster.push_back(l);
      }
    }
    for (int l : cluster)
    {
      clustered[l] = 1;
    }
    for (std::size_t a = 0; a + 1 < cluster.size(); a++)
    {
      const std::complex<double> lambda = modes[cluster[a]].lambda;
      std::size_t best = a;
      double most = -1.0;
      for (std::size_t b = a; b < cluster.size(); b++)
      {
        derivative(lambda, phi[cluster[b]], y);
        const double self = std::abs(Pairing(comm, phi[cluster[b]], y));
        if (self > most)
        {
          most = self;
          best = b;
        }
      }
      std::swap(cluster[a], cluster[best]);
      const ComplexVector &p = phi[cluster[a]];
      derivative(lambda, p, y);
      const std::complex<double> pp = Pairing(comm, p, y);
      for (std::size_t b = a + 1; b < cluster.size(); b++)
      {
        auto &q = phi[cluster[b]];
        const std::complex<double> c = Pairing(comm, q, y) / pp;
        q.AXPY(-c, p);
      }
    }
  }
  auto gamma_rows = [&](const ComplexVector &v)
  {
    std::vector<std::complex<double>> rows;
    rows.reserve(iface.count);
    const double *vr = v.Real().HostRead(), *vi = v.Imag().HostRead();
    for (int i = 0; i < nt; i++)
    {
      if (iface.gamma[i])
      {
        rows.emplace_back(vr[i], vi[i]);
      }
    }
    return rows;
  };
  for (int k = 0; k < num_conv; k++)
  {
    // The eigenvalue refined to the root of φᵀ (K + λC + λ²M) φ = 0 nearest the
    // eigensolve's: the pencil being complex symmetric, its error is about the square of
    // the eigenvector's, where the error of the eigensolve's enters the mode's term near
    // its pole amplified by 1 / |iω - λ|². Then the eigenvector normalized, φᵀ (2λM + C) φ
    // = 1, and the rows of Γ of (K + λC + λ²M) φ.
    K->Mult(phi[k], y);
    M->Mult(phi[k], z);
    t = 0.0;
    if (C)
    {
      C->Mult(phi[k], t);
    }
    const std::complex<double> pk = Pairing(comm, phi[k], y), pm = Pairing(comm, phi[k], z),
                               pc = C ? Pairing(comm, phi[k], t) : 0.0;
    const std::complex<double> lambda = NearestRoot(pm, pc, pk, modes[k].lambda);
    modes[k].lambda = lambda;
    const std::complex<double> scale = 1.0 / std::sqrt(2.0 * lambda * pm + pc);
    y.AXPY(lambda * lambda, z);
    y.AXPY(lambda, t);
    y *= scale;
    phi[k] *= scale;
    modes[k].u = gamma_rows(y);
  }
  // The pairings with the vectors, one vector at a time.
  for (int j = 0; j < num_vectors; j++)
  {
    vector(j, y);
    for (int k = 0; k < num_conv; k++)
    {
      modes[k].pairings.push_back(Pairing(comm, phi[k], y));
    }
  }
  if (stats)
  {
    stats->solves = ksp.NumTotalMult();
    stats->iterations = ksp.NumTotalMultIterations();
    stats->seconds = MPI_Wtime() - t0;
    stats->factor_seconds = held_solve->seconds;
  }
  return modes;
#else
  MFEM_CONTRACT_VAR(space_op);
  MFEM_CONTRACT_VAR(iface);
  MFEM_CONTRACT_VAR(solve);
  MFEM_CONTRACT_VAR(omega);
  MFEM_CONTRACT_VAR(opts);
  MFEM_CONTRACT_VAR(vector);
  MFEM_CONTRACT_VAR(num_vectors);
  MFEM_CONTRACT_VAR(stats);
  MFEM_ABORT("The environment's modes need Palace built with SLEPc!");
  return {};
#endif
}

}  // namespace palace
