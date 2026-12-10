// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "modeeigensolver.hpp"

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <limits>
#include <numeric>
#include <mfem.hpp>
#include "fem/bilinearform.hpp"
#include "fem/coefficient.hpp"
#include "fem/fespace.hpp"
#include "fem/integrator.hpp"
#include "linalg/amg.hpp"
#include "linalg/ams.hpp"
#include "linalg/arpack.hpp"
#include "linalg/blockprecond.hpp"
#include "linalg/cudss.hpp"
#include "linalg/gmg.hpp"
#include "linalg/iterative.hpp"
#include "linalg/mumps.hpp"
#include "linalg/rap.hpp"
#include "linalg/slepc.hpp"
#include "linalg/solver.hpp"
#include "linalg/strumpack.hpp"
#include "linalg/superlu.hpp"
#include "models/boundarymodeoperator.hpp"
#include "models/materialoperator.hpp"
#include "models/surfaceterms.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/iodata.hpp"

namespace palace
{

using namespace std::complex_literals;

namespace
{

constexpr bool skip_zeros = false;

// Whether any of the coefficients has entries on any process.
bool AnyNonEmpty(MPI_Comm comm,
                 std::initializer_list<const MaterialPropertyCoefficient *> coeffs)
{
  bool any = false;
  for (const auto *coeff : coeffs)
  {
    any = any || !coeff->empty();
  }
  Mpi::GlobalOr(1, &any, comm);
  return any;
}

#if defined(MFEM_USE_MUMPS)
// Block low-rank compression tolerance of MUMPS: as for the other problem types
// (ConfigurePreconditionerSolver in ksp.cpp), MUMPS compresses its factorization only with
// "STRUMPACKCompressionType": "BLR", and otherwise factors the matrix exactly.
double GetMumpsBLRTol(const config::LinearSolverData &linear)
{
  return (linear.strumpack_compression_type == SparseCompression::BLR)
             ? linear.strumpack_lr_tol
             : 0.0;
}
#endif

}  // namespace

ModeEigenSolver::ModeEigenSolver(
    const MaterialOperator &mat_op, const mfem::Vector *normal, SurfaceTerms &surface_terms,
    const FiniteElementSpace &nd_fespace, const FiniteElementSpace &h1_fespace,
    const mfem::Array<int> &dbc_tdof_list, int num_modes, int num_vec, double eig_tol,
    EigenvalueSolver::WhichType which_eig, const config::LinearSolverData &linear,
    EigenSolverBackend eigen_backend, int verbose, MPI_Comm solver_comm)
  : num_modes(num_modes), num_vec(num_vec), eig_tol(eig_tol), which_eig(which_eig),
    linear(linear), eigen_backend(eigen_backend), verbose(verbose), mat_op(mat_op),
    normal(normal), surface_terms(surface_terms), nd_fespace(nd_fespace),
    h1_fespace(h1_fespace), dbc_tdof_list(dbc_tdof_list)
{
  // Assemble Atn, Btn = -Atn^T, Btt locally (no BMO available on this path).
  std::tie(owned_Atnr, owned_Atni) =
      mode_assembly::AssembleAtn(nd_fespace, h1_fespace, mat_op, normal);
  owned_Btnr.reset(owned_Atnr->Transpose());
  *owned_Btnr *= -1.0;
  if (owned_Atni)
  {
    owned_Btni.reset(owned_Atni->Transpose());
    *owned_Btni *= -1.0;
  }
  auto [bttr_tmp, btti_tmp] = mode_assembly::AssembleBtt(nd_fespace, mat_op, normal);
  owned_Bttr = std::move(bttr_tmp);

  Atnr = owned_Atnr.get();
  Atni = owned_Atni.get();
  Btnr = owned_Btnr.get();
  Btni = owned_Btni.get();
  Bttr = owned_Bttr.get();
  mode_op_model = std::make_unique<mode_assembly::ModeOperatorModel>(
      nd_fespace, h1_fespace, mat_op, normal, surface_terms, *Bttr, Atnr, Atni, Btnr,
      dbc_tdof_list);

  Init(solver_comm);
}

ModeEigenSolver::ModeEigenSolver(BoundaryModeOperator &bmo,
                                 const mfem::Array<int> &dbc_tdof_list, int num_modes,
                                 int num_vec, double eig_tol,
                                 EigenvalueSolver::WhichType which_eig,
                                 const config::LinearSolverData &linear,
                                 EigenSolverBackend eigen_backend, int verbose)
  : num_modes(num_modes), num_vec(num_vec), eig_tol(eig_tol), which_eig(which_eig),
    linear(linear), eigen_backend(eigen_backend), verbose(verbose),
    mat_op(bmo.GetMaterialOp()), normal(nullptr), surface_terms(bmo.GetSurfaceTerms()),
    nd_fespace(bmo.GetNDSpace()), h1_fespace(bmo.GetH1Space()), bmo(&bmo),
    dbc_tdof_list(dbc_tdof_list)
{
  // Alias BMO-owned frequency-independent matrices; no local assembly.
  Atnr = bmo.GetAtnr();
  Atni = bmo.GetAtni();
  Btnr = bmo.GetBtnr();
  Btni = bmo.GetBtni();
  Bttr = bmo.GetBtt();
  mode_op_model = std::make_unique<mode_assembly::ModeOperatorModel>(
      nd_fespace, h1_fespace, mat_op, nullptr, surface_terms, *Bttr, Atnr, Atni, Btnr,
      dbc_tdof_list, bmo.GetPermittivityField(), bmo.GetInvPermeabilityField());

  Init(nd_fespace.GetComm());
}

void ModeEigenSolver::Init(MPI_Comm solver_comm)
{
  nd_size = nd_fespace.GetTrueVSize();
  h1_size = h1_fespace.GetTrueVSize();

  // Build the frequency-independent block B matrix. Btn is real-only; Btt and the zero
  // H1 diagonal placeholder make up the rest.
  Vector d(h1_size);
  d.UseDevice(false);
  d = 0.0;
  mfem::SparseMatrix diag(d);
  auto Dnn = std::make_unique<mfem::HypreParMatrix>(
      h1_fespace.Get().GetComm(), h1_fespace.Get().GlobalTrueVSize(),
      h1_fespace.Get().GetTrueDofOffsets(), &diag);
  auto [Br, Bi] = BuildSystemMatrixB(Bttr, nullptr, Btnr, Btni, Dnn.get());
  opB = std::make_unique<ComplexWrapperOperator>(std::move(Br), std::move(Bi));

  // Initial space which satisfies the Dirichlet BCs.
  v0.SetSize(nd_size + h1_size);
  v0.UseDevice(true);
  v0 = std::complex<double>(1.0, 0.0);
  linalg::SetSubVector(v0, nd_size, nd_size + h1_size, 0.0);
  linalg::SetSubVector(v0, dbc_tdof_list, 0.0);

  // Pick a communicator for the solvers: `solver_comm` if non-null (WavePort sub-
  // communicator), else the FE space comm. Ranks with no DOFs and no solver_comm
  // (WavePort non-port ranks) skip solver setup entirely.
  const bool use_mg = bmo && bmo->GetNDSpaceHierarchy().GetNumLevels() > 1;
  MPI_Comm configure_comm = (solver_comm != MPI_COMM_NULL) ? solver_comm
                            : (nd_size > 0)                ? nd_fespace.GetComm()
                                                           : MPI_COMM_NULL;
  this->solver_comm = configure_comm;
  reduced_model = std::make_unique<WavePortReducedModel>(
      num_modes, eig_tol, nd_size, h1_size, configure_comm, !bmo, *mode_op_model, *opB);
  if (configure_comm != MPI_COMM_NULL)
  {
    if (use_mg)
    {
      SetUpMultigridLinearSolver(configure_comm);
    }
    else
    {
      SetUpLinearSolver(configure_comm);
    }
    SetUpEigenSolver(configure_comm);
  }
}

void ModeEigenSolver::AssembleFrequencyDependent(std::complex<double> omega, double sigma)
{
  last_assembled_omega = omega;
  last_assembled_sigma = sigma;
  opA = mode_op_model->Assemble(omega, sigma);
  if (mode_op_model->HasFrequencyDependentB())
  {
    const auto *B0 = dynamic_cast<const mfem::HypreParMatrix *>(opB->Real());
    MFEM_VERIFY(B0, "Expected assembled real boundary mode matrix B!");
    opB_omega = mode_op_model->AssembleB(*B0, omega);
  }
}

ModeEigenSolver::SolveResult ModeEigenSolver::Solve(std::complex<double> omega,
                                                    double sigma)
{
  sigma_cached = sigma;
  omega_cached = omega;
  reduced_model->ResetSolution();

  const bool real_frequency = (omega.imag() == 0.0);
  const bool local_solver_rank = (solver_comm != MPI_COMM_NULL);
  const bool local_can_reduce = real_frequency && reduced_model->IsReady();

  // The affine path deliberately skips the FE-space collective assembly. Port-solver ranks
  // decide whether the reduced solve is accepted, then communicate that decision over the
  // FE-space communicator so non-port ranks skip (or enter) the exact assembly in lockstep.
  int reduce_not_ready =
      (local_solver_rank && reduced_model->IsEnabled() && !local_can_reduce) ? 1 : 0;
  Mpi::GlobalMax(1, &reduce_not_ready, nd_fespace.GetComm());

  bool local_reduced_accepted = false;
  if (local_can_reduce && !reduce_not_ready)
  {
    // The accepted online path evaluates only preprojected exact affine components. It does
    // not assemble the full finite-element operator.
    local_reduced_accepted = reduced_model->TrySolve(omega.real(), sigma);
  }
  const bool reduced_attempted = reduced_model->IsEnabled() && !reduce_not_ready;
  int reduced_rejected =
      (local_solver_rank && reduced_attempted && !local_reduced_accepted) ? 1 : 0;
  Mpi::GlobalMax(1, &reduced_rejected, nd_fespace.GetComm());

  if (reduced_attempted && !reduced_rejected)
  {
    if (local_solver_rank)
    {
      reduced_model->RecordReducedSolve();
      return {num_modes, sigma};
    }
    // This rank has no port unknowns, but must return without entering the full assembly
    // because the port ranks accepted the affine solve.
    return {0, sigma};
  }
  if (local_can_reduce && reduced_rejected)
  {
    reduced_model->RecordFallback();
  }

  // Truth/fallback and all complex-frequency queries retain the original exact assembly.
  // All FE-space ranks reach this call together.
  AssembleFrequencyDependent(omega, sigma);

  // The sparse matrix sum and doubled-real block construction below are MPI-collective on
  // the FE space communicator. Wave-port sparse-direct solvers run on a subcommunicator,
  // so assemble the complex-aware preconditioner on all ranks before non-port ranks
  // return. direct_pc_op only carries the assembled real matrix (2N x 2N in the
  // doubled-real case) into MfemWrapperSolver::SetOperator; its Mult is not meaningful.
  //
  // With complex_coarse_solve (and without pc_mat_real), the preconditioner is the exact
  // complex-valued matrix. Otherwise, it is the real-valued approximation Ar + Ai, as for
  // the coarse solve of MfemWrapperSolver, rather than Ar alone: the loss terms, which are
  // imaginary at a real frequency, have the sign of the stiffness term of their block, so
  // Ar + Ai keeps their magnitude. The conductivity term dominates the system matrix in a
  // conductor meshed as a volume, where Ar is that of vacuum. The terms of second-order
  // absorbing boundaries have the opposite sign: above their passivity limit at the shift,
  // where they would cancel part of the stiffness, they take their magnitude
  // (ModeOperatorModel::AddSecondOrderFarfieldRealPreconditioner).
  direct_pc_op.reset();
  direct_pc_block_form = false;
  if (!block_pc_ptr)
  {
    const auto *Ar = dynamic_cast<const mfem::HypreParMatrix *>(opA->Real());
    const auto *Ai = dynamic_cast<const mfem::HypreParMatrix *>(opA->Imag());
    MFEM_VERIFY(!opA->Real() || Ar, "Expected assembled real boundary mode matrix!");
    MFEM_VERIFY(!opA->Imag() || Ai, "Expected assembled imaginary boundary mode matrix!");
    MFEM_VERIFY(Ar || Ai, "Empty boundary mode preconditioner matrix!");
    const bool complex_pc = linear.complex_coarse_solve && !linear.pc_mat_real;
    if (complex_pc && (normal || (Ar && Ai)))
    {
      // Wave-port solves must preserve the doubled dimension even when one matrix part is
      // absent: real and complex frequencies can otherwise alternate between N and 2N,
      // which sparse direct solvers cannot reuse. Preserve the existing BoundaryMode
      // behavior, where a purely real operator is factored at size N.
      // A = [Ar, Ai]
      //     [Ai, -Ar]
      // MfemWrapperSolver solves A [xr; -xi] = [br; bi].
      mfem::Array2D<const mfem::HypreParMatrix *> blocks(2, 2);
      mfem::Array2D<double> block_coeffs(2, 2);
      blocks(0, 0) = Ar;
      blocks(0, 1) = Ai;
      blocks(1, 0) = Ai;
      blocks(1, 1) = Ar;
      block_coeffs(0, 0) = 1.0;
      block_coeffs(0, 1) = 1.0;
      block_coeffs(1, 0) = 1.0;
      block_coeffs(1, 1) = -1.0;
      std::unique_ptr<Operator> P(mfem::HypreParMatrixFromBlocks(blocks, &block_coeffs));
      direct_pc_op = std::make_unique<ComplexWrapperOperator>(std::move(P), nullptr);
      direct_pc_block_form = true;
    }
    else if (Ar && Ai)
    {
      std::unique_ptr<mfem::HypreParMatrix> P(mfem::Add(1.0, *Ar, 1.0, *Ai));
      mode_op_model->AddSecondOrderFarfieldRealPreconditioner(omega, sigma, P);
      direct_pc_op = std::make_unique<ComplexWrapperOperator>(std::move(P), nullptr);
    }
    else
    {
      const Operator *P =
          Ar ? static_cast<const Operator *>(Ar) : static_cast<const Operator *>(Ai);
      direct_pc_op = std::make_unique<ComplexWrapperOperator>(P, nullptr);
    }
  }

  // Ranks configured without a solver (wave port non-port ranks) return after assembly.
  if (!ksp || !eigen)
  {
    return {0, sigma};
  }

  if (block_pc_ptr)
  {
    // Multigrid path: assemble preconditioner operators at all levels and set on the
    // block-diagonal preconditioner. The outer Krylov solver gets the monolithic opA.
    // The preconditioner is built at the real frequency Re(omega), with the loss terms of
    // the system matrix at that frequency (see AssembleAttPreconditioner); the further
    // imaginary parts of the complex-ω operator are carried only by the monolithic opA
    // above, so the matching system matrix still sees the full complex frequency.
    att_mg_op = AssembleAttPreconditioner(omega.real(), sigma);
    ann_mg_op = AssembleAnnPreconditioner(omega.real());
    block_pc_ptr->SetBlockOperators(*att_mg_op, *ann_mg_op);

    // Set the off-diagonal operator -sigma*Btn for block lower-triangular preconditioning.
    // This captures the shift-and-invert coupling that dominates the off-diagonal. Btn has
    // the terms of second-order absorbing boundaries, at the real frequency Re(omega).
    if (Btnr && std::abs(sigma) > 0.0)
    {
      auto sBtnr = std::make_unique<mfem::HypreParMatrix>(*Btnr);
      *sBtnr *= -sigma;
      std::unique_ptr<mfem::HypreParMatrix> sBtni;
      mode_op_model->AddSecondOrderFarfieldLowerBlock(omega.real(), sigma, sBtnr, sBtni);
      shifted_Btn_op =
          std::make_unique<ComplexWrapperOperator>(std::move(sBtnr), std::move(sBtni));
      block_pc_ptr->SetOffDiagonalOperator(shifted_Btn_op.get());
    }
    else
    {
      block_pc_ptr->SetOffDiagonalOperator(nullptr);
    }

    ksp->SetOperators(*opA, *opA);  // opA passed twice; pc uses block_pc_ptr
  }
  else
  {
    MFEM_VERIFY(direct_pc_op, "Missing complex-aware boundary mode preconditioner!");
    direct_pc->SetCallerBlockForm(direct_pc_block_form);
    ksp->SetOperators(*opA, *direct_pc_op);
  }
  eigen->SetOperators(opB_omega ? *opB_omega : *opB, *opA,
                      EigenvalueSolver::ScaleType::NONE);

  // Every exact solve starts from the same vector, so that its result depends on the
  // frequency and the shift only, not on the solves before it. Within a degenerate pair of
  // modes (TE11 of a circular guide), the solver selects the projection of the start onto
  // the pair, a polarization which depends on the frequency only: it is the same at every
  // frequency in a homogeneous guide, and where the fields of the pair change with
  // frequency, it turns continuously. The mode of the previous frequency is a poor start in
  // a homogeneous guide: it is already a mode at the next frequency, with only roundoff
  // along the other wanted modes, the second vector of its own pair among them, so roundoff
  // decides which of them converge. From any single start, the second vector of an exactly
  // degenerate pair still grows from roundoff only, so the index of a mode above such a
  // pair is not reliable.
  eigen->SetInitialSpace(v0);

  int num_conv = eigen->Solve();
  if (real_frequency)
  {
    reduced_model->RecordExactSolve();
  }

  // Build a permutation sorted by proximity to the shift target so that mode ordering is
  // consistent across eigensolver backends (ARPACK vs SLEPc sort eigenvalues differently).
  // The shift sigma = -kn_target^2, so kn_target = sqrt(-sigma). Sorting by ascending
  // complex distance |kn - kn_target| (mode_assembly::TargetDistance, shared with the
  // reduced wave-port solve) puts the mode closest to the target first. Ranking on
  // |Re{kn} - kn_target| alone would let a strongly evanescent mode of a lossy
  // cross-section outrank the propagating mode. The stable sort keeps the backend order for
  // exact ties.
  const double kn_target = std::sqrt(-sigma);
  std::vector<double> distance(num_conv);
  for (int i = 0; i < num_conv; i++)
  {
    distance[i] = mode_assembly::TargetDistance(
        mode_assembly::PropagationConstant(-sigma - 1.0 / eigen->GetEigenvalue(i), omega),
        kn_target);
  }
  mode_perm.resize(num_conv);
  std::iota(mode_perm.begin(), mode_perm.end(), 0);
  std::ranges::stable_sort(mode_perm,
                           [&distance](int a, int b) { return distance[a] < distance[b]; });

  if (real_frequency && num_conv > 0)
  {
    reduced_model->ObserveExactEigenvectors(num_conv, *eigen, mode_perm);
  }
  return {num_conv, sigma};
}

void ModeEigenSolver::SetSynthesisTol(double eig_tol_new, double ksp_tol_new)
{
  eig_tol = eig_tol_new;
  if (eigen)
  {
    eigen->SetTol(eig_tol);
  }
  if (ksp)
  {
    ksp->SetRelTol(ksp_tol_new);
  }
}

void ModeEigenSolver::ConfigureReducedModelTraining(std::size_t max_basis_size)
{
  reduced_model->ConfigureTraining(max_basis_size);
}

void ModeEigenSolver::EnableReducedModel(double adaptive_tol, double basis_limit_factor)
{
  // The basis is only stored on the processes with port unknowns. A reduced solve costs
  // O(n³) for n basis vectors, in the dense eigenvalue problem, and an exact solve of the
  // sparse cross-section problem with N unknowns roughly O(N^{3/2}), so the reduced model
  // is only used with a basis of at most basis_limit_factor·√N vectors.
  unsigned long long basis_size = reduced_model->GetBasisSize();
  Mpi::GlobalMax(1, &basis_size, nd_fespace.GetComm());
  std::size_t basis_limit = 0;
  if (basis_limit_factor > 0.0)
  {
    const auto num_unknowns =
        static_cast<double>(nd_fespace.GlobalTrueVSize() + h1_fespace.GlobalTrueVSize());
    basis_limit =
        std::max(static_cast<std::size_t>(basis_limit_factor * std::sqrt(num_unknowns)),
                 std::size_t{1});
  }
  reduced_model->Enable(basis_size > 0, basis_size, basis_limit, adaptive_tol, opA.get(),
                        last_assembled_omega, last_assembled_sigma);
}

std::complex<double> ModeEigenSolver::GetEigenvalue(int i) const
{
  return reduced_model->HasSolution() ? reduced_model->GetEigenvalue(i)
                                      : eigen->GetEigenvalue(mode_perm[i]);
}

double ModeEigenSolver::GetError(int i, EigenvalueSolver::ErrorType type) const
{
  if (reduced_model->HasSolution())
  {
    MFEM_VERIFY(type == EigenvalueSolver::ErrorType::BACKWARD,
                "Reduced mode solutions only provide backward errors!");
    return reduced_model->GetBackwardError(i);
  }
  return eigen->GetError(mode_perm[i], type);
}

void ModeEigenSolver::GetEigenvector(int i, ComplexVector &x) const
{
  if (reduced_model->HasSolution())
  {
    reduced_model->GetEigenvector(i, x);
  }
  else
  {
    eigen->GetEigenvector(mode_perm[i], x);
  }
}

std::complex<double> ModeEigenSolver::GetPropagationConstant(int i) const
{
  return mode_assembly::PropagationConstant(-sigma_cached - 1.0 / GetEigenvalue(i),
                                            omega_cached);
}
bool ModeEigenSolver::IsPropagating(std::complex<double> kn)
{
  return std::abs(kn.imag()) < 0.1 * std::abs(kn.real()) && std::abs(kn.real()) > 0.0;
}

bool ModeEigenSolver::GainsEnergy(std::complex<double> kn) const
{
  // The components of second-order absorbing boundaries are those which make B depend on
  // frequency, and only exist with boundary elements on some process.
  return mode_op_model->HasFrequencyDependentB() &&
         kn.imag() > 10.0 * eig_tol * std::abs(kn);
}

bool ModeEigenSolver::IsAffectedByNonPassiveFarfield(std::complex<double> kn,
                                                     const ComplexVector &e) const
{
  if (GainsEnergy(kn))
  {
    return true;
  }
  if (!mode_op_model->IsAboveSecondOrderFarfieldPassivityLimit(omega_cached, kn))
  {
    return false;
  }
  MPI_Comm comm = nd_fespace.GetComm();
  ComplexVector y(e.Size()), et(e.Size()), Bet(e.Size());
  y.UseDevice(true);
  et.UseDevice(true);
  Bet.UseDevice(true);
  y = 0.0;
  mode_op_model->AddMultSecondOrderFarfieldTerms(omega_cached, kn, e, y);
  et = e;
  {
    Vector etnr(et.Real(), nd_size, h1_size), etni(et.Imag(), nd_size, h1_size);
    etnr = 0.0;
    etni = 0.0;
  }
  opB->Mult(et, Bet);
  const double share = std::abs(linalg::Dot(comm, y, e));
  const double norm = std::norm(kn) * std::abs(linalg::Dot(comm, Bet, et));
  return norm > 0.0 &&
         share > std::max(0.01 * std::abs(kn.imag()) / std::abs(kn), 1.0e-12) * norm;
}

const char *ModeEigenSolver::SecondOrderFarfieldGainHint()
{
  return "The second-order absorbing boundary condition (\"Absorbing\" with \"Order\": 2) "
         "is not passive on the edges of the cross-section where the effective index of a "
         "mode exceeds √2 times the refractive index of the material: it then injects "
         "energy into the mode, so that its loss is underestimated, or it gains energy "
         "along the guide (Im{kn} > 0). The first-order absorbing boundary condition is "
         "passive, and an absorbing boundary further from the guide carries less of the "
         "field of such a mode.";
}

double ModeEigenSolver::EstimateRoundoffError(const ComplexVector &e) const
{
  // The real parts of the constant (with the curl-curl) and permittivity components.
  const mfem::HypreParMatrix *C = nullptr, *M = nullptr;
  for (const auto &component : mode_op_model->GetComponents())
  {
    if (component.type == mode_assembly::CoefficientType::CONSTANT)
    {
      C = component.Ar.get();
    }
    else if (component.type == mode_assembly::CoefficientType::OMEGA_SQUARED)
    {
      M = component.Ar.get();
    }
  }
  MFEM_VERIFY(C && M, "Missing constant or permittivity terms of the mode matrix!");

  MPI_Comm comm = nd_fespace.GetComm();
  const int n = e.Size();
  MFEM_VERIFY(n == C->Height(), "Unexpected size of the boundary mode eigenvector!");
  Vector u(n), v(n);
  u.UseDevice(true);
  v.UseDevice(true);
  {
    const auto *er = e.Real().HostRead(), *ei = e.Imag().HostRead();
    auto *U = u.HostWrite();
    for (int k = 0; k < n; k++)
    {
      U[k] = std::hypot(er[k], ei[k]);
    }
  }
  // uᵀ|A|u with a copy of A with the magnitudes of its entries, built for each call rather
  // than kept: the solver of a wave port lives for the whole simulation.
  auto AbsDot = [&](const mfem::HypreParMatrix &A)
  {
    mfem::HypreParMatrix B(A);
    B.HostReadWrite();
    auto *hB = (hypre_ParCSRMatrix *)B;
    for (hypre_CSRMatrix *block : {hypre_ParCSRMatrixDiag(hB), hypre_ParCSRMatrixOffd(hB)})
    {
      auto *data = hypre_CSRMatrixData(block);
      for (HYPRE_Int k = 0; k < hypre_CSRMatrixNumNonzeros(block); k++)
      {
        data[k] = std::abs(data[k]);
      }
    }
    B.HypreRead();
    B.Mult(u, v);
    return linalg::Dot(comm, u, v);
  };
  const double roundoff = AbsDot(*C);
  const double permittivity = std::norm(omega_cached) * AbsDot(*M);

  // |eₜᴴ Cₜₜ eₜ| of the transverse field (curl-curl, London and surface inductance terms),
  // with the real C.
  ComplexVector et(n), Cet(n);
  et.UseDevice(true);
  Cet.UseDevice(true);
  et = e;
  linalg::SetSubVector(et, nd_size, n, 0.0);
  C->Mult(et.Real(), Cet.Real());
  C->Mult(et.Imag(), Cet.Imag());
  const double constant = std::abs(linalg::Dot(comm, Cet, et));

  const double denominator = constant + permittivity;
  return (denominator > 0.0)
             ? 0.3 * std::numeric_limits<double>::epsilon() * roundoff / denominator
             : 0.0;
}

const char *ModeEigenSolver::RoundoffErrorHint()
{
  return "The mode solve loses precision when the smallest elements are many orders of "
         "magnitude smaller than the wavelength. If the materials do not depend on "
         "frequency, solve at a higher frequency, where the effective index and impedance "
         "of a quasi-TEM line barely change, or avoid elements much smaller than needed.";
}

ModeEigenSolver::ComplexHypreParMatrix ModeEigenSolver::BuildSystemMatrixB(
    const mfem::HypreParMatrix *Bttr, const mfem::HypreParMatrix *Btti,
    const mfem::HypreParMatrix *Btnr, const mfem::HypreParMatrix *Btni,
    const mfem::HypreParMatrix *Dnn) const
{
  // Construct the 2x2 block matrices for the eigenvalue problem A e = lambda B e.
  // B = [Btt, 0; Btn, Dnn] where Btn = Atn^T and Dnn is the zero diagonal.
  mfem::Array2D<const mfem::HypreParMatrix *> blocks(2, 2);
  blocks(0, 0) = Bttr;
  blocks(0, 1) = nullptr;
  blocks(1, 0) = Btnr;
  blocks(1, 1) = Dnn;
  std::unique_ptr<mfem::HypreParMatrix> Br(mfem::HypreParMatrixFromBlocks(blocks));

  std::unique_ptr<mfem::HypreParMatrix> Bi;
  if (Btti || Btni)
  {
    // NOTE: Currently unreachable (Btt, Btn are real for real permeability). If complex
    // permeability is added, zero placeholder blocks would be needed here too (same as
    // the imaginary A block above) to prevent HypreParMatrixFromBlocks sizing errors.
    blocks(0, 0) = Btti;
    blocks(0, 1) = nullptr;
    blocks(1, 0) = Btni;
    blocks(1, 1) = nullptr;
    Bi.reset(mfem::HypreParMatrixFromBlocks(blocks));
  }

  // Eliminate boundary true dofs constrained by Dirichlet BCs.
  Br->EliminateBC(dbc_tdof_list, Operator::DIAG_ZERO);
  if (Bi)
  {
    Bi->EliminateBC(dbc_tdof_list, Operator::DIAG_ZERO);
  }

  return {std::move(Br), std::move(Bi)};
}

void ModeEigenSolver::SetUpLinearSolver(MPI_Comm comm)
{
  // GMRES iterative solver preconditioned with a sparse direct solver.
  auto gmres = std::make_unique<GmresSolver<ComplexOperator>>(comm, verbose);
  gmres->SetInitialGuess(false);
  gmres->SetRelTol(linear.tol);
  gmres->SetMaxIter(linear.max_it);
  gmres->SetRestartDim(linear.max_size);
  gmres->SetOrthogonalization(linear.gs_orthog);
  gmres->EnableTimer();

  // Select sparse direct solver type. Multigrid (AMS, BoomerAMG) is not applicable for
  // the combined ND+H1 block system, so fall back to a sparse direct solver.
  LinearSolver pc_type = linear.type;
  if (pc_type == LinearSolver::DEFAULT || pc_type == LinearSolver::AMS ||
      pc_type == LinearSolver::BOOMER_AMG)
  {
    // Same preference as for frequency domain problems (IoData::CheckConfiguration).
#if defined(MFEM_USE_STRUMPACK)
    pc_type = LinearSolver::STRUMPACK;
#elif defined(MFEM_USE_SUPERLU)
    pc_type = LinearSolver::SUPERLU;
#elif defined(MFEM_USE_MUMPS)
    pc_type = LinearSolver::MUMPS;
#elif defined(MFEM_USE_CUDSS)
    pc_type = LinearSolver::CUDSS;
#else
    MFEM_ABORT("ModeEigenSolver requires building with STRUMPACK, SuperLU_DIST, "
               "MUMPS, or cuDSS!");
#endif
  }
  else if (pc_type == LinearSolver::SUPERLU)
  {
#if !defined(MFEM_USE_SUPERLU)
    MFEM_ABORT("Solver was not built with SuperLU_DIST support, please choose a "
               "different solver!");
#endif
  }
  else if (pc_type == LinearSolver::STRUMPACK || pc_type == LinearSolver::STRUMPACK_MP)
  {
#if !defined(MFEM_USE_STRUMPACK)
    MFEM_ABORT("Solver was not built with STRUMPACK support, please choose a "
               "different solver!");
#endif
  }
  else if (pc_type == LinearSolver::MUMPS)
  {
#if !defined(MFEM_USE_MUMPS)
    MFEM_ABORT("Solver was not built with MUMPS support, please choose a "
               "different solver!");
#endif
  }
  else if (pc_type == LinearSolver::CUDSS)
  {
#if !defined(MFEM_USE_CUDSS)
    MFEM_ABORT("Solver was not built with cuDSS support, please choose a "
               "different solver");
#endif
  }

  // A wave-port exact solve can transition between real and complex frequencies, changing
  // the doubled-real sparsity pattern. Disable symbolic reuse only for that case; preserve
  // the existing behavior for BoundaryMode and real-matrix preconditioners.
  const bool reorder_reuse = !normal || !linear.complex_coarse_solve || linear.pc_mat_real;
  auto pc = std::make_unique<MfemWrapperSolver<ComplexOperator>>(
      [&]() -> std::unique_ptr<mfem::Solver>
      {
        if (pc_type == LinearSolver::SUPERLU)
        {
#if defined(MFEM_USE_SUPERLU)
          return std::make_unique<SuperLUSolver>(comm, linear.sym_factorization,
                                                 linear.superlu_3d, reorder_reuse,
                                                 verbose - 1);
#endif
        }
        else if (pc_type == LinearSolver::STRUMPACK ||
                 pc_type == LinearSolver::STRUMPACK_MP)
        {
#if defined(MFEM_USE_STRUMPACK)
          // Without the mapping of the elimination tree by factor size (not measured
          // here): a mode solve factors a 2D matrix for few solves, so its cost is the
          // factorization, which the STRUMPACK default mapping by operations balances.
          return std::make_unique<StrumpackSolver>(
              comm, linear.sym_factorization, linear.strumpack_compression_type,
              linear.strumpack_lr_tol, linear.strumpack_butterfly_l,
              linear.strumpack_lossy_precision, reorder_reuse, verbose - 1, false);
#endif
        }
        else if (pc_type == LinearSolver::MUMPS)
        {
#if defined(MFEM_USE_MUMPS)
          return std::make_unique<MumpsSolver>(
              comm, MatrixSymmetry::UNSYMMETRIC, linear.sym_factorization,
              GetMumpsBLRTol(linear), reorder_reuse, verbose - 1);
#endif
        }
        else if (pc_type == LinearSolver::CUDSS)
        {
#if defined(MFEM_USE_CUDSS)
          return std::make_unique<CuDSSSolver>(comm, MatrixSymmetry::UNSYMMETRIC,
                                               linear.sym_factorization, reorder_reuse,
                                               verbose - 1);
#endif
        }
        MFEM_ABORT("Unsupported linear solver type for boundary mode solver!");
        return {};
      }(),
      false, false, false, reorder_reuse);
  direct_pc = pc.get();
  ksp = std::make_unique<ComplexKspSolver>(std::move(gmres), std::move(pc));
}

void ModeEigenSolver::SetUpMultigridLinearSolver(MPI_Comm comm)
{
  MFEM_VERIFY(bmo, "Multigrid linear solver requires BMO ctor (2D domain path)!");
  const int print = verbose - 1;

  // Determine coarse solver types for the ND and H1 blocks from the config. The default
  // type is resolved in IoData (sparse direct for frequency-domain problems, AMS
  // otherwise). For the H1 block, AMS is not applicable — use BoomerAMG instead.
  LinearSolver nd_pc_type = linear.type;
  LinearSolver h1_pc_type = linear.type;

  if (nd_pc_type == LinearSolver::BOOMER_AMG)
  {
    Mpi::Warning(comm,
                 "BoomerAMG is not well-suited for the Nedelec system matrix, consider "
                 "using another solver.\n");
  }
  if (h1_pc_type == LinearSolver::AMS)
  {
    h1_pc_type = LinearSolver::BOOMER_AMG;
    Mpi::Print(" Multigrid coarse solve: AMS for ND block, BoomerAMG for H1 block\n");
  }

  // Helper to create a coarse solver from the type.
  auto MakeCoarseSolver =
      [&](LinearSolver type) -> std::unique_ptr<MfemWrapperSolver<ComplexOperator>>
  {
    switch (type)
    {
      case LinearSolver::AMS:
        MFEM_VERIFY(bmo, "AMS coarse solver requires BMO ctor (2D domain path)!");
        return std::make_unique<MfemWrapperSolver<ComplexOperator>>(
            std::make_unique<HypreAmsSolver>(
                bmo->GetNDSpaceHierarchy().GetFESpaceAtLevel(0),
                bmo->GetH1AuxSpaceHierarchy().GetFESpaceAtLevel(0), linear.ams_max_it,
                linear.mg_smooth_it, linear.ams_vector_interp, linear.ams_singular_op,
                linear.amg_agg_coarsen, linear.ams_agglomeration_target, print),
            true, linear.complex_coarse_solve, linear.drop_small_entries,
            linear.reorder_reuse);
      case LinearSolver::BOOMER_AMG:
        return std::make_unique<MfemWrapperSolver<ComplexOperator>>(
            std::make_unique<BoomerAmgSolver>(1, linear.mg_smooth_it,
                                              linear.amg_agg_coarsen, print),
            true, linear.complex_coarse_solve, linear.drop_small_entries,
            linear.reorder_reuse);
      case LinearSolver::SUPERLU:
#if defined(MFEM_USE_SUPERLU)
        return std::make_unique<MfemWrapperSolver<ComplexOperator>>(
            std::make_unique<SuperLUSolver>(comm, linear.sym_factorization,
                                            linear.superlu_3d, true, print),
            false, linear.complex_coarse_solve, linear.drop_small_entries,
            linear.reorder_reuse);
#else
        MFEM_ABORT("Solver was not built with SuperLU_DIST support!");
        return {};
#endif
      case LinearSolver::STRUMPACK:
      case LinearSolver::STRUMPACK_MP:
#if defined(MFEM_USE_STRUMPACK)
        // Without the mapping of the elimination tree by factor size, as in
        // SetUpLinearSolver.
        return std::make_unique<MfemWrapperSolver<ComplexOperator>>(
            std::make_unique<StrumpackSolver>(
                comm, linear.sym_factorization, linear.strumpack_compression_type,
                linear.strumpack_lr_tol, linear.strumpack_butterfly_l,
                linear.strumpack_lossy_precision, true, print, false),
            false, linear.complex_coarse_solve, linear.drop_small_entries,
            linear.reorder_reuse);
#else
        MFEM_ABORT("Solver was not built with STRUMPACK support!");
        return {};
#endif
      case LinearSolver::MUMPS:
#if defined(MFEM_USE_MUMPS)
        return std::make_unique<MfemWrapperSolver<ComplexOperator>>(
            std::make_unique<MumpsSolver>(comm, MatrixSymmetry::UNSYMMETRIC,
                                          linear.sym_factorization, GetMumpsBLRTol(linear),
                                          true, print),
            false, linear.complex_coarse_solve, linear.drop_small_entries,
            linear.reorder_reuse);
#else
        MFEM_ABORT("Solver was not built with MUMPS support!");
        return {};
#endif
      case LinearSolver::CUDSS:
#if defined(MFEM_USE_CUDSS)
        return std::make_unique<MfemWrapperSolver<ComplexOperator>>(
            std::make_unique<CuDSSSolver>(comm, MatrixSymmetry::UNSYMMETRIC,
                                          linear.sym_factorization, true, print),
            false, linear.complex_coarse_solve, linear.drop_small_entries,
            linear.reorder_reuse);
#else
        MFEM_ABORT("Solver was not built with cuDSS support!");
        return {};
#endif
      default:
        MFEM_ABORT("Unsupported coarse solver type for multigrid boundary mode solver!");
        return {};
    }
  };

  // ND block: p-multigrid with Hiptmair distributive relaxation smoothing.
  const auto nd_P = bmo->GetNDSpaceHierarchy().GetProlongationOperators();
  const auto nd_G =
      bmo->GetNDSpaceHierarchy().GetDiscreteInterpolators(bmo->GetH1AuxSpaceHierarchy());
  auto nd_gmg = std::make_unique<GeometricMultigridSolver<ComplexOperator>>(
      comm, MakeCoarseSolver(nd_pc_type), nd_P, &nd_G, linear.mg_cycle_it,
      linear.mg_smooth_it, linear.mg_smooth_order, linear.mg_smooth_sf_max,
      linear.mg_smooth_sf_min, linear.mg_smooth_cheby_4th);
  nd_gmg->EnableTimer();

  // H1 block: p-multigrid with Chebyshev smoothing.
  const auto h1_P = bmo->GetH1SpaceHierarchy().GetProlongationOperators();
  auto h1_gmg = std::make_unique<GeometricMultigridSolver<ComplexOperator>>(
      comm, MakeCoarseSolver(h1_pc_type), h1_P, nullptr, linear.mg_cycle_it,
      linear.mg_smooth_it, linear.mg_smooth_order, linear.mg_smooth_sf_max,
      linear.mg_smooth_sf_min, linear.mg_smooth_cheby_4th);
  h1_gmg->EnableTimer();

  // Combine into block-diagonal preconditioner.
  auto block_pc = std::make_unique<BlockDiagonalPreconditioner<ComplexOperator>>(
      nd_size, std::move(nd_gmg), std::move(h1_gmg));
  block_pc_ptr = block_pc.get();

  // Outer Krylov solver — use the user-configured type from Solver.Linear.KSPType.
  std::unique_ptr<IterativeSolver<ComplexOperator>> krylov;
  switch (linear.krylov_solver)
  {
    case KrylovSolver::CG:
      krylov = std::make_unique<CgSolver<ComplexOperator>>(comm, verbose);
      break;
    case KrylovSolver::FGMRES:
      {
        auto fgmres = std::make_unique<FgmresSolver<ComplexOperator>>(comm, verbose);
        fgmres->SetRestartDim(linear.max_size);
        fgmres->SetOrthogonalization(linear.gs_orthog);
        krylov = std::move(fgmres);
      }
      break;
    case KrylovSolver::GMRES:
    case KrylovSolver::DEFAULT:
    default:
      {
        auto gmres = std::make_unique<GmresSolver<ComplexOperator>>(comm, verbose);
        gmres->SetRestartDim(linear.max_size);
        gmres->SetOrthogonalization(linear.gs_orthog);
        krylov = std::move(gmres);
      }
      break;
  }
  krylov->SetInitialGuess(linear.initial_guess);
  krylov->SetRelTol(linear.tol);
  krylov->SetMaxIter(linear.max_it);
  krylov->EnableTimer();

  ksp = std::make_unique<ComplexKspSolver>(std::move(krylov), std::move(block_pc));
}

std::unique_ptr<ComplexMultigridOperator>
ModeEigenSolver::AssembleAttPreconditioner(double omega, double sigma) const
{
  MFEM_VERIFY(bmo, "AssembleAttPreconditioner requires BMO ctor (2D domain path)!");
  const auto &nd_spaces = bmo->GetNDSpaceHierarchy();
  const auto &h1_aux_spaces = bmo->GetH1AuxSpaceHierarchy();
  const auto n_levels = nd_spaces.GetNumLevels();
  auto B = std::make_unique<ComplexMultigridOperator>(n_levels);

  // Material coefficients (same at all levels — indexed by element attribute, not by p).
  // The 2D MaterialOperator exposes the scalar out-of-plane μ⁻¹ directly via
  // GetCurlCurlInvPermeability(); material rotation (if any) was baked into iodata before
  // the operator was built.
  const auto &attr_to_mat = mat_op.GetAttributeToMaterial();
  MaterialPropertyCoefficient muinv_cc_func(attr_to_mat,
                                            mat_op.GetCurlCurlInvPermeability());

  // Preconditioner mass coefficient, from that of the system matrix at the real frequency
  // ω: -ω² ε (1 - i tan(δ)) + iωσ - σ_shift ν (+ London), with the in-plane inverse
  // permeability rotated by 90 degrees, ν, of Btt (mode_assembly::
  // GetTransverseInvPermeability). When pc_mat_shifted is enabled
  // (config), use absolute values of the real terms to ensure well-conditioning near the
  // shift target (where -ω² ε + kₙ²/μ ≈ 0). This follows SpaceOperator's pc_mat_shifted
  // pattern. As for frequency domain problems (SpaceOperator::AssemblePreconditioner), the
  // loss terms, imaginary in the system matrix, form the imaginary part of the
  // preconditioner, or with pc_mat_real, their magnitudes are added to its real part, with
  // |ε| for the permittivity. The conductivity term dominates the system matrix in a
  // conductor meshed as a volume, where a preconditioner without it would be that of
  // vacuum.
  const bool shifted = linear.pc_mat_shifted, real_pc = linear.pc_mat_real;
  const double mass_coeff = shifted ? std::abs(omega * omega) : (-omega * omega);
  const double shift_coeff = shifted ? std::abs(sigma) : (-sigma);
  const auto *eps = bmo->GetPermittivityField();
  const auto *mu = bmo->GetInvPermeabilityField();
  const auto &permittivity =
      real_pc ? mat_op.GetPermittivityAbs() : mat_op.GetPermittivityReal();
  const auto nu =
      mode_assembly::GetTransverseInvPermeability(mat_op.GetInvPermeability(), normal);
  auto eps_mass =
      mode_assembly::MakeMaterialCoefficient(attr_to_mat, permittivity, mass_coeff, eps);
  auto mu_mass = mode_assembly::MakeMaterialCoefficient(attr_to_mat, nu, shift_coeff, mu);
  auto mu_curl = mode_assembly::MakeMaterialCoefficient(
      attr_to_mat, mat_op.GetCurlCurlInvPermeability(), 1.0, mu);
  MaterialPropertyCoefficient fr(mat_op.MaxCeedAttribute());
  if (!eps)
  {
    fr.AddCoefficient(attr_to_mat, permittivity, mass_coeff);
  }
  if (!mu)
  {
    fr.AddCoefficient(attr_to_mat, nu, shift_coeff);
  }
  if (mat_op.HasLondonDepth())
  {
    fr.AddCoefficient(attr_to_mat, mat_op.GetInvLondonDepth(), 1.0);
  }
  MaterialPropertyCoefficient fi(mat_op.MaxCeedAttribute());
  if (mat_op.HasConductivity())
  {
    (real_pc ? fr : fi)
        .AddCoefficient(attr_to_mat, mat_op.GetConductivity(),
                        real_pc ? std::abs(omega) : omega);
  }
  MaterialPropertyCoefficient eps_imag(mat_op.MaxCeedAttribute());
  if (!real_pc && mat_op.HasLossTangent())
  {
    (eps ? eps_imag : fi)
        .AddCoefficient(attr_to_mat, mat_op.GetPermittivityImag(), -omega * omega);
  }
  // Frequency-dependent permittivity beyond ε∞: Re g is mass-like, shifted like the
  // ε∞ mass; Im g is loss-like, treated as the other imaginary terms above.
  for (std::size_t i = 0; i < mat_op.NumFrequencyDependentPermittivityMaterials(); i++)
  {
    if (mat_op.HasFrequencyDependentPermittivityA2(i) &&
        mat_op.HasFrequencyDependentPermittivitySupport(i))
    {
      const auto g = mat_op.EvaluateFrequencyDependentPermittivityA2(
          i, std::complex<double>(0.0, omega));
      const auto attrs =
          mat_op.GetCeedAttributes(mat_op.GetFrequencyDependentPermittivityAttributes(i));
      fr.AddMaterialProperty(attrs, shifted ? std::abs(g.real()) : g.real());
      if (g.imag() != 0.0)
      {
        (real_pc ? fr : fi).AddMaterialProperty(attrs, g.imag());
      }
    }
  }

  // Boundary coefficients, with the losses of the resistive surface impedance, absorbing,
  // surface conductivity, and rational impedance boundaries in the same way (with the real
  // and imaginary parts of the complex coefficients summed for pc_mat_real, like in
  // SpaceOperator, and the magnitude of those of absorbing boundaries next to a
  // frequency-dependent material, see SurfaceTerms).
  const int max_bdr_attr = mat_op.MaxCeedBdrAttribute();
  MaterialPropertyCoefficient fbr(max_bdr_attr), fbi(max_bdr_attr);
  auto &fb_loss = real_pc ? fbr : fbi;
  const double damp_coeff = real_pc ? std::abs(omega) : omega;
  surface_terms.AddStiffnessBdrCoefficients(1.0, fbr);
  surface_terms.AddMassBdrCoefficients(mass_coeff, fbr);
  surface_terms.AddDampingBdrCoefficients(damp_coeff, fb_loss);
  surface_terms.AddPreconditionerExtraSystemBdrMassCoefficients(omega, fbr, fb_loss);
  // The boundary mass -σ β(ω) M of second-order absorbing boundaries (see
  // mode_assembly::ModeOperatorModel), shifted like the domain term of Btt, with the terms
  // of the system, except for the magnitude next to a frequency-dependent material or in a
  // real-valued preconditioner, like the damping of the absorbing boundaries.
  for (int i = 0; i < surface_terms.GetNumSecondOrderFarfieldTerms(); i++)
  {
    const auto coeff =
        shift_coeff * surface_terms.GetSecondOrderFarfieldTermScale(i, omega);
    if (real_pc || i > 0)
    {
      surface_terms.AddSecondOrderFarfieldTermCoefficients(i, fb_loss, std::abs(coeff));
    }
    else
    {
      surface_terms.AddSecondOrderFarfieldTermCoefficients(i, fbr, coeff.real());
      surface_terms.AddSecondOrderFarfieldTermCoefficients(i, fbi, coeff.imag());
    }
  }
  const bool has_imag = AnyNonEmpty(solver_comm, {&eps_imag, &fi, &fbi});

  // Assemble ND operators at all levels, and the auxiliary H1 operators for Hiptmair
  // smoothing from the same mass coefficients. Unlike SpaceOperator's configured-coarse/
  // active-fine split, the real domain coefficients are always nonzero.
  auto AssembleND = [&](const MaterialPropertyCoefficient *muinv,
                        const MaterialPropertyCoefficient &f,
                        const MaterialPropertyCoefficient &fb)
  {
    BilinearForm a(nd_spaces.GetFinestFESpace());
    if (muinv && (eps || mu))
    {
      a.AddDomainIntegrator<CurlCurlIntegrator>(mu_curl).SetMaterialField(mu);
      if (eps)
      {
        a.AddDomainIntegrator<VectorFEMassIntegrator>(eps_mass).SetMaterialField(eps);
      }
      if (mu)
      {
        a.AddDomainIntegrator<VectorFEMassIntegrator>(mu_mass).SetMaterialField(mu);
      }
      if (!f.empty())
      {
        a.AddDomainIntegrator<VectorFEMassIntegrator>(f);
      }
    }
    else if (muinv)
    {
      a.AddDomainIntegrator<CurlCurlMassIntegrator>(*muinv, f);
    }
    else if (!f.empty())
    {
      a.AddDomainIntegrator<VectorFEMassIntegrator>(f);
    }
    if (!muinv && !eps_imag.empty())
    {
      a.AddDomainIntegrator<VectorFEMassIntegrator>(eps_imag).SetMaterialField(eps);
    }
    if (!fb.empty())
    {
      a.AddBoundaryIntegrator<VectorFEMassIntegrator>(fb);
    }
    return a.Assemble(nd_spaces, skip_zeros);
  };
  auto AssembleAux = [&](const MaterialPropertyCoefficient &f,
                         const MaterialPropertyCoefficient &fb, bool real)
  {
    BilinearForm a(h1_aux_spaces.GetFinestFESpace());
    if (real && eps)
    {
      a.AddDomainIntegrator<DiffusionIntegrator>(eps_mass).SetMaterialField(eps);
    }
    if (real && mu)
    {
      a.AddDomainIntegrator<DiffusionIntegrator>(mu_mass).SetMaterialField(mu);
    }
    if (!f.empty())
    {
      a.AddDomainIntegrator<DiffusionIntegrator>(f);
    }
    if (!real && !eps_imag.empty())
    {
      a.AddDomainIntegrator<DiffusionIntegrator>(eps_imag).SetMaterialField(eps);
    }
    if (!fb.empty())
    {
      a.AddBoundaryIntegrator<DiffusionIntegrator>(fb);
    }
    return a.Assemble(h1_aux_spaces, skip_zeros);
  };
  auto att_ops = AssembleND(&muinv_cc_func, fr, fbr);
  auto att_aux_ops = AssembleAux(fr, fbr, true);
  std::vector<std::unique_ptr<Operator>> att_i_ops(n_levels), att_aux_i_ops(n_levels);
  if (has_imag)
  {
    att_i_ops = AssembleND(nullptr, fi, fbi);
    att_aux_i_ops = AssembleAux(fi, fbi, false);
  }
  for (std::size_t l = 0; l < n_levels; l++)
  {
    auto B_l = std::make_unique<ComplexParOperator>(
        std::move(att_ops[l]), std::move(att_i_ops[l]), nd_spaces.GetFESpaceAtLevel(l));
    if (l < bmo->GetNDDbcTDofLists().size())
    {
      B_l->SetEssentialTrueDofs(bmo->GetNDDbcTDofLists()[l],
                                Operator::DiagonalPolicy::DIAG_ONE);
    }
    B->AddOperator(std::move(B_l));

    auto B_aux_l = std::make_unique<ComplexParOperator>(std::move(att_aux_ops[l]),
                                                        std::move(att_aux_i_ops[l]),
                                                        h1_aux_spaces.GetFESpaceAtLevel(l));
    if (l < bmo->GetH1AuxDbcTDofLists().size())
    {
      B_aux_l->SetEssentialTrueDofs(bmo->GetH1AuxDbcTDofLists()[l],
                                    Operator::DiagonalPolicy::DIAG_ONE);
    }
    B->AddAuxiliaryOperator(std::move(B_aux_l));
  }

  return B;
}

std::unique_ptr<ComplexMultigridOperator>
ModeEigenSolver::AssembleAnnPreconditioner(double omega) const
{
  MFEM_VERIFY(bmo, "AssembleAnnPreconditioner requires BMO ctor (2D domain path)!");
  const auto &h1_spaces = bmo->GetH1SpaceHierarchy();
  const auto n_levels = h1_spaces.GetNumLevels();
  auto B = std::make_unique<ComplexMultigridOperator>(n_levels);

  // Material coefficients matching the system matrix at the real frequency ω, with the
  // negative diffusion from the IBP and the mass coefficient ω² ε (1 - i tan(δ)) - iωσ
  // (- London), whose loss terms are treated as for the ND block (see
  // AssembleAttPreconditioner), and the diffusion with the in-plane inverse permeability
  // rotated by 90 degrees, ν, of Ann (mode_assembly::GetTransverseInvPermeability).
  // In-plane tensors (μ⁻¹, ε) and scalar out-of-plane components are already in the
  // local frame.
  const auto &attr_to_mat = mat_op.GetAttributeToMaterial();
  const bool real_pc = linear.pc_mat_real;
  const auto *eps = bmo->GetPermittivityField();
  const auto *mu = bmo->GetInvPermeabilityField();
  auto neg_muinv_func = mode_assembly::MakeMaterialCoefficient(
      attr_to_mat,
      mode_assembly::GetTransverseInvPermeability(mat_op.GetInvPermeability(), normal),
      -1.0, mu);
  const auto &permittivity =
      real_pc ? mat_op.GetPermittivityAbsScalar() : mat_op.GetPermittivityScalar();
  auto eps_mass =
      mode_assembly::MakeMaterialCoefficient(attr_to_mat, permittivity, omega * omega, eps);
  MaterialPropertyCoefficient fr(mat_op.MaxCeedAttribute());
  if (!eps)
  {
    fr.AddCoefficient(attr_to_mat, permittivity, omega * omega);
  }
  if (mat_op.HasLondonDepth())
  {
    fr.AddCoefficient(attr_to_mat, mat_op.GetInvLondonDepthScalar(), -1.0);
  }
  MaterialPropertyCoefficient fi(mat_op.MaxCeedAttribute());
  if (mat_op.HasConductivity())
  {
    (real_pc ? fr : fi)
        .AddCoefficient(attr_to_mat, mat_op.GetConductivityScalar(),
                        real_pc ? -std::abs(omega) : -omega);
  }
  MaterialPropertyCoefficient eps_imag(mat_op.MaxCeedAttribute());
  if (!real_pc && mat_op.HasLossTangent())
  {
    (eps ? eps_imag : fi)
        .AddCoefficient(attr_to_mat, mat_op.GetPermittivityImagScalar(), omega * omega);
  }
  // Frequency-dependent permittivity beyond ε∞: -g, with the opposite sign of the ND
  // block in both real and imaginary slots.
  for (std::size_t i = 0; i < mat_op.NumFrequencyDependentPermittivityMaterials(); i++)
  {
    if (mat_op.HasFrequencyDependentPermittivityA2(i) &&
        mat_op.HasFrequencyDependentPermittivitySupport(i))
    {
      const auto g = mat_op.EvaluateFrequencyDependentPermittivityA2(
          i, std::complex<double>(0.0, omega));
      const auto attrs =
          mat_op.GetCeedAttributes(mat_op.GetFrequencyDependentPermittivityAttributes(i));
      fr.AddMaterialProperty(attrs, -g.real());
      if (g.imag() != 0.0)
      {
        (real_pc ? fr : fi).AddMaterialProperty(attrs, -g.imag());
      }
    }
  }

  // Boundary coefficients, with the opposite sign of those of the ND block.
  const int max_bdr_attr = mat_op.MaxCeedBdrAttribute();
  MaterialPropertyCoefficient fbr(max_bdr_attr), fbi(max_bdr_attr);
  auto &fb_loss = real_pc ? fbr : fbi;
  const double damp_coeff = real_pc ? std::abs(omega) : omega;
  surface_terms.AddStiffnessBdrCoefficients(-1.0, fbr);
  surface_terms.AddMassBdrCoefficients(omega * omega, fbr);
  surface_terms.AddScalarDampingBdrCoefficients(-damp_coeff, fb_loss);
  {
    MaterialPropertyCoefficient robin_r(max_bdr_attr), robin_i(max_bdr_attr);
    auto &robin_loss = real_pc ? robin_r : robin_i;
    surface_terms.AddScalarPreconditionerExtraSystemBdrMassCoefficients(omega, robin_r,
                                                                        robin_loss);
    for (auto [robin, fb] : {std::pair{&robin_r, &fbr}, std::pair{&robin_i, &fbi}})
    {
      if (!robin->empty())
      {
        *robin *= -1.0;
        fb->AddCoefficient(robin->GetAttributeToMaterial(), robin->GetMaterialProperties());
      }
    }
  }
  // The boundary diffusion -β(ω) D of second-order absorbing boundaries (see
  // mode_assembly::ModeOperatorModel), as for the ND block, with the opposite sign.
  MaterialPropertyCoefficient dfbr(max_bdr_attr), dfbi(max_bdr_attr);
  auto &dfb_loss = real_pc ? dfbr : dfbi;
  for (int i = 0; i < surface_terms.GetNumSecondOrderFarfieldTerms(); i++)
  {
    const auto beta = surface_terms.GetSecondOrderFarfieldTermScale(i, omega);
    if (real_pc || i > 0)
    {
      surface_terms.AddSecondOrderFarfieldTermCoefficients(i, dfb_loss, -std::abs(beta));
    }
    else
    {
      surface_terms.AddSecondOrderFarfieldTermCoefficients(i, dfbr, -beta.real());
      surface_terms.AddSecondOrderFarfieldTermCoefficients(i, dfbi, -beta.imag());
    }
  }
  const bool has_imag = AnyNonEmpty(solver_comm, {&eps_imag, &fi, &fbi, &dfbi});

  // Assemble H1 operators at all levels using hierarchy-aware assembly.
  auto AssembleH1 = [&](const MaterialPropertyCoefficient *neg_muinv,
                        const MaterialPropertyCoefficient &f,
                        const MaterialPropertyCoefficient &fb,
                        const MaterialPropertyCoefficient &dfb)
  {
    BilinearForm a(h1_spaces.GetFinestFESpace());
    if (neg_muinv && (eps || mu))
    {
      a.AddDomainIntegrator<DiffusionIntegrator>(*neg_muinv).SetMaterialField(mu);
      if (eps)
      {
        a.AddDomainIntegrator<MassIntegrator>(eps_mass).SetMaterialField(eps);
      }
      if (!f.empty())
      {
        a.AddDomainIntegrator<MassIntegrator>(f);
      }
    }
    else if (neg_muinv)
    {
      a.AddDomainIntegrator<DiffusionMassIntegrator>(*neg_muinv, f);
    }
    else if (!f.empty())
    {
      a.AddDomainIntegrator<MassIntegrator>(f);
    }
    if (!neg_muinv && !eps_imag.empty())
    {
      a.AddDomainIntegrator<MassIntegrator>(eps_imag).SetMaterialField(eps);
    }
    if (!fb.empty())
    {
      a.AddBoundaryIntegrator<MassIntegrator>(fb);
    }
    if (!dfb.empty())
    {
      a.AddBoundaryIntegrator<DiffusionIntegrator>(dfb);
    }
    return a.Assemble(h1_spaces, skip_zeros);
  };
  auto ann_ops = AssembleH1(&neg_muinv_func, fr, fbr, dfbr);
  std::vector<std::unique_ptr<Operator>> ann_i_ops(n_levels);
  if (has_imag)
  {
    ann_i_ops = AssembleH1(nullptr, fi, fbi, dfbi);
  }
  for (std::size_t l = 0; l < n_levels; l++)
  {
    auto B_l = std::make_unique<ComplexParOperator>(
        std::move(ann_ops[l]), std::move(ann_i_ops[l]), h1_spaces.GetFESpaceAtLevel(l));
    if (l < bmo->GetH1DbcTDofLists().size())
    {
      B_l->SetEssentialTrueDofs(bmo->GetH1DbcTDofLists()[l],
                                Operator::DiagonalPolicy::DIAG_ONE);
    }
    B->AddOperator(std::move(B_l));
  }

  return B;
}

void ModeEigenSolver::SetUpEigenSolver(MPI_Comm comm)
{
  constexpr int print = 0;
  EigenSolverBackend type = eigen_backend;

  if (type == EigenSolverBackend::SLEPC)
  {
#if !defined(PALACE_WITH_SLEPC)
    MFEM_ABORT("Solver was not built with SLEPc support, please choose a "
               "different solver!");
#endif
  }
  else if (type == EigenSolverBackend::ARPACK)
  {
#if !defined(PALACE_WITH_ARPACK)
    MFEM_ABORT("Solver was not built with ARPACK support, please choose a "
               "different solver!");
#endif
  }
  else  // Default choice
  {
#if defined(PALACE_WITH_SLEPC)
    type = EigenSolverBackend::SLEPC;
#elif defined(PALACE_WITH_ARPACK)
    type = EigenSolverBackend::ARPACK;
#else
#error "ModeEigenSolver requires building with ARPACK or SLEPc!"
#endif
  }

  if (type == EigenSolverBackend::ARPACK)
  {
#if defined(PALACE_WITH_ARPACK)
    auto arpack = std::make_unique<arpack::ArpackEPSSolver>(comm, print);
    arpack->SetNumModes(num_modes, num_vec);
    arpack->SetTol(eig_tol);
    arpack->SetWhichEigenpairs(which_eig);
    arpack->SetLinearSolver(*ksp);
    eigen = std::move(arpack);
#endif
  }
  else  // EigenSolverBackend::SLEPC
  {
#if defined(PALACE_WITH_SLEPC)
    auto slepc = std::make_unique<slepc::SlepcEPSSolver>(comm, print);
    slepc->SetType(slepc::SlepcEigenvalueSolver::Type::KRYLOVSCHUR);
    slepc->SetProblemType(slepc::SlepcEigenvalueSolver::ProblemType::GEN_NON_HERMITIAN);
    slepc->SetNumModes(num_modes, num_vec);
    slepc->SetTol(eig_tol);
    slepc->SetWhichEigenpairs(which_eig);
    slepc->SetLinearSolver(*ksp);
    eigen = std::move(slepc);
#endif
  }
}

}  // namespace palace
