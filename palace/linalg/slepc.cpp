// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "slepc.hpp"

#if defined(PALACE_WITH_SLEPC)

#include <algorithm>
#include <cmath>
#include <petsc.h>
#include <slepc.h>
#include <mfem.hpp>
#include "linalg/divfree.hpp"
#include "linalg/nleps.hpp"
#include "linalg/rap.hpp"
#include "utils/communication.hpp"

static PetscErrorCode __mat_apply_EPS_A0(Mat, Vec, Vec);
static PetscErrorCode __mat_apply_EPS_A1(Mat, Vec, Vec);
static PetscErrorCode __mat_apply_EPS_B(Mat, Vec, Vec);
static PetscErrorCode __pc_apply_EPS(PC, Vec, Vec);
static PetscErrorCode __mat_apply_PEPLinear_L0(Mat, Vec, Vec);
static PetscErrorCode __mat_apply_PEPLinear_L1(Mat, Vec, Vec);
static PetscErrorCode __mat_apply_PEPLinear_B(Mat, Vec, Vec);
static PetscErrorCode __pc_apply_PEPLinear(PC, Vec, Vec);
static PetscErrorCode __mat_apply_PEP_A0(Mat, Vec, Vec);
static PetscErrorCode __mat_apply_PEP_A1(Mat, Vec, Vec);
static PetscErrorCode __mat_apply_PEP_A2(Mat, Vec, Vec);
static PetscErrorCode __mat_apply_PEP_B(Mat, Vec, Vec);
static PetscErrorCode __pc_apply_PEP(PC, Vec, Vec);
// for NEP
static PetscErrorCode __mat_apply_NEP_A(Mat, Vec, Vec);
static PetscErrorCode __mat_apply_NEP_J(Mat, Vec, Vec);
static PetscErrorCode __mat_apply_NEP_B(Mat, Vec, Vec);
static PetscErrorCode __pc_apply_NEP(PC, Vec, Vec);
static PetscErrorCode __form_NEP_function(NEP, PetscScalar, Mat, Mat, void *);
static PetscErrorCode __form_NEP_jacobian(NEP, PetscScalar, Mat, void *);

using namespace std::complex_literals;

namespace
{

// SLEPc solves the small dense problems of its solvers (DS) on every process, and needs
// all of them to get the same result. LAPACK does not guarantee bitwise identical results
// on different processes (MKL does not on some processors), and then the processes can
// disagree on convergence and deadlock. Make all processes use the solution of the first
// one instead, which SLEPc's solvers broadcast in DSSynchronize.
inline PetscErrorCode SynchronizeDS(DS ds)
{
  return DSSetParallel(ds, DS_PARALLEL_SYNCHRONIZED);
}

inline PetscErrorCode FromPetscVec(Vec x, palace::ComplexVector &y, int block = 0,
                                   int nblocks = 1)
{
  PetscInt n;
  const PetscScalar *px;
  PetscMemType mtype;
  PetscCall(VecGetLocalSize(x, &n));
  MFEM_ASSERT(y.Size() * nblocks == n,
              "Invalid size mismatch for PETSc vector conversion!");
  PetscCall(VecGetArrayReadAndMemType(x, &px, &mtype));
  y.Set(px + block * n / nblocks, n / nblocks, PetscMemTypeDevice(mtype));
  PetscCall(VecRestoreArrayReadAndMemType(x, &px));
  return PETSC_SUCCESS;
}

inline PetscErrorCode FromPetscVec(Vec x, palace::ComplexVector &y1,
                                   palace::ComplexVector &y2,
                                   std::vector<palace::ComplexVector> *ya = nullptr)
{
  // Blocks [y1; y2; ya...] of equal size.
  PetscInt n;
  const PetscScalar *px;
  PetscMemType mtype;
  PetscCall(VecGetLocalSize(x, &n));
  const PetscInt nb = 2 + (ya ? static_cast<PetscInt>(ya->size()) : 0);
  MFEM_ASSERT(y1.Size() == n / nb && y2.Size() == n / nb,
              "Invalid size mismatch for PETSc vector conversion!");
  PetscCall(VecGetArrayReadAndMemType(x, &px, &mtype));
  y1.Set(px, n / nb, PetscMemTypeDevice(mtype));
  y2.Set(px + n / nb, n / nb, PetscMemTypeDevice(mtype));
  for (PetscInt j = 2; j < nb; j++)
  {
    (*ya)[j - 2].Set(px + j * (n / nb), n / nb, PetscMemTypeDevice(mtype));
  }
  PetscCall(VecRestoreArrayReadAndMemType(x, &px));
  return PETSC_SUCCESS;
}

inline PetscErrorCode ToPetscVec(const palace::ComplexVector &x, Vec y, int block = 0,
                                 int nblocks = 1)
{
  PetscInt n;
  PetscScalar *py;
  PetscMemType mtype;
  PetscCall(VecGetLocalSize(y, &n));
  MFEM_ASSERT(x.Size() * nblocks == n,
              "Invalid size mismatch for PETSc vector conversion!");
  PetscCall(VecGetArrayWriteAndMemType(y, &py, &mtype));
  x.Get(py + block * n / nblocks, n / nblocks, PetscMemTypeDevice(mtype));
  PetscCall(VecRestoreArrayWriteAndMemType(y, &py));
  return PETSC_SUCCESS;
}

inline PetscErrorCode ToPetscVec(const palace::ComplexVector &x1,
                                 const palace::ComplexVector &x2, Vec y,
                                 const std::vector<palace::ComplexVector> *xa = nullptr)
{
  // Blocks [x1; x2; xa...] of equal size. Every block is written: with write access, the
  // values not written are undefined.
  PetscInt n;
  PetscScalar *py;
  PetscMemType mtype;
  PetscCall(VecGetLocalSize(y, &n));
  const PetscInt nb = 2 + (xa ? static_cast<PetscInt>(xa->size()) : 0);
  MFEM_ASSERT(x1.Size() == n / nb && x2.Size() == n / nb,
              "Invalid size mismatch for PETSc vector conversion!");
  PetscCall(VecGetArrayWriteAndMemType(y, &py, &mtype));
  x1.Get(py, n / nb, PetscMemTypeDevice(mtype));
  x2.Get(py + n / nb, n / nb, PetscMemTypeDevice(mtype));
  for (PetscInt j = 2; j < nb; j++)
  {
    (*xa)[j - 2].Get(py + j * (n / nb), n / nb, PetscMemTypeDevice(mtype));
  }
  PetscCall(VecRestoreArrayWriteAndMemType(y, &py));
  return PETSC_SUCCESS;
}

}  // namespace

namespace palace::slepc
{

namespace
{

inline PetscErrorCode ConfigurePetscDevice()
{
  // Tell PETSc to use the same CUDA or HIP device as MFEM.
  if (mfem::Device::Allows(mfem::Backend::CUDA_MASK))
  {
    PetscCall(PetscOptionsSetValue(NULL, "-use_gpu_aware_mpi",
                                   mfem::Device::GetGPUAwareMPI() ? "1" : "0"));
    PetscCall(PetscOptionsSetValue(NULL, "-device_select_cuda",
                                   std::to_string(mfem::Device::GetId()).c_str()));
    // PetscCall(PetscOptionsSetValue(NULL, "-bv_type", "svec"));
    // PetscCall(PetscOptionsSetValue(NULL, "-vec_type", "cuda"));
  }
  if (mfem::Device::Allows(mfem::Backend::HIP_MASK))
  {
    PetscCall(PetscOptionsSetValue(NULL, "-use_gpu_aware_mpi",
                                   mfem::Device::GetGPUAwareMPI() ? "1" : "0"));
    PetscCall(PetscOptionsSetValue(NULL, "-device_select_hip",
                                   std::to_string(mfem::Device::GetId()).c_str()));
    // PetscCall(PetscOptionsSetValue(NULL, "-bv_type", "svec"));
    // PetscCall(PetscOptionsSetValue(NULL, "-vec_type", "hip"));
  }
  return PETSC_SUCCESS;
}

inline VecType PetscVecType()
{
  if (mfem::Device::Allows(mfem::Backend::CUDA_MASK))
  {
    return VECCUDA;
  }
  if (mfem::Device::Allows(mfem::Backend::HIP_MASK))
  {
    return VECHIP;
  }
  return VECSTANDARD;
}

inline void ConfigurePCShell(ST st, void *ctx, PetscErrorCode (*__pc_apply)(PC, Vec, Vec))
{
  KSP ksp;
  PC pc;
  PalacePetscCall(STGetKSP(st, &ksp));
  PalacePetscCall(KSPGetPC(ksp, &pc));
  PalacePetscCall(PCSetType(pc, PCSHELL));
  PalacePetscCall(PCShellSetContext(pc, ctx));
  PalacePetscCall(PCShellSetApply(pc, __pc_apply));
}

inline void ConfigureRG(RG rg, PetscReal lr, PetscReal ur, PetscReal li, PetscReal ui,
                        bool complement = false)
{
  PalacePetscCall(RGSetType(rg, RGINTERVAL));
  PalacePetscCall(RGIntervalSetEndpoints(rg, lr, ur, li, ui));
  if (complement)
  {
    PalacePetscCall(RGSetComplement(rg, PETSC_TRUE));
  }
}

PetscErrorCode __eps_first_cycle_monitor(EPS eps, PetscInt its, PetscInt nconv,
                                         PetscScalar *eigr, PetscScalar *eigi,
                                         PetscReal *errest, PetscInt nest, void *ctx)
{
  PetscFunctionBeginUser;
  static_cast<SlepcEPSSolverBase *>(ctx)->EndFirstCycle();
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode __eps_first_restart_test(EPS eps, PetscScalar eigr, PetscScalar eigi,
                                        PetscReal res, PetscReal *errest, void *ctx)
{
  // The error estimate relative to the eigenvalue (as EPS_CONV_REL), with a margin at the
  // first restart (see SlepcEPSSolverBase::Solve).
  constexpr PetscReal first_restart_margin = 0.1;
  PetscFunctionBeginUser;
  PetscInt its;
  PetscCall(EPSConvergedRelative(eps, eigr, eigi, res, errest, nullptr));
  PetscCall(EPSGetIterationNumber(eps, &its));
  if (its == 1)
  {
    *errest /= first_restart_margin;
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

// [test only] SLEPc's basic stopping test, which also saves the final Krylov basis when the
// solver stops: the locked Schur vectors, the Arnoldi vectors of the last cycle and the
// next one, before the last update of the basis.
PetscErrorCode __eps_stopping_save_basis(EPS eps, PetscInt its, PetscInt max_it,
                                         PetscInt nconv, PetscInt nev,
                                         EPSConvergedReason *reason, void *ctx)
{
  PetscFunctionBeginUser;
  PetscCall(EPSStoppingBasic(eps, its, max_it, nconv, nev, reason, nullptr));
  if (*reason != EPS_CONVERGED_ITERATING)
  {
    DS ds;
    BV bv;
    PetscInt n;
    PetscCall(EPSGetDS(eps, &ds));
    PetscCall(DSGetDimensions(ds, &n, nullptr, nullptr, nullptr));
    PetscCall(EPSGetBV(eps, &bv));
    static_cast<SlepcEPSSolverBase *>(ctx)->SaveFinalBasis(bv, n);
    static_cast<SlepcEPSSolverBase *>(ctx)->SaveFinalRelation(eps);
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

}  // namespace

// [test only] LAPACK's generalized eigenvalue solver (also declared in utils/aaa.hpp).
extern "C" void zggev_(char *, char *, int *, std::complex<double> *, int *,
                       std::complex<double> *, int *, std::complex<double> *,
                       std::complex<double> *, std::complex<double> *, int *,
                       std::complex<double> *, int *, std::complex<double> *, int *,
                       double *, int *);

void ConfigureQualityFactorRegion(RG rg, PetscReal s, double q_min)
{
  // For λ = iω, |Q| = |ω| / (2 |Im{ω}|) >= q_min if |Re{ω}| / (2 |Im{ω}|) =
  // Im{λ} / (2 |Re{λ}|) >= (q_min² - 1/4)^½, for damped (Re{λ} < 0) and growing modes. The
  // region is a trapezoid from Im{λ} = s up to far above any eigenvalue near the target.
  MFEM_VERIFY(s > 0.0 && q_min > 0.5,
              "Invalid target or minimum quality factor for the eigenvalue region!");
  const PetscReal a = 0.5 / std::sqrt(q_min * q_min - 0.25);
  const PetscReal h = 1.0e3 * std::max(PetscReal(1.0), s);
  PetscScalar v[4] = {PetscScalar(-a * s, s), PetscScalar(a * s, s), PetscScalar(a * h, h),
                      PetscScalar(-a * h, h)};
  PalacePetscCall(RGSetType(rg, RGPOLYGON));
  PalacePetscCall(RGPolygonSetVertices(rg, 4, v, nullptr));
}

void Initialize(int &argc, char **&argv, const char rc_file[], const char help[])
{
  ConfigurePetscDevice();
  PalacePetscCall(SlepcInitialize(&argc, &argv, rc_file, help));

  // Remove default PETSc signal handling, since it can be confusing when the errors occur
  // not from within SLEPc/PETSc.
  PalacePetscCall(PetscPopSignalHandler());
}

void Initialize()
{
  ConfigurePetscDevice();
  PalacePetscCall(SlepcInitializeNoArguments());

  // Remove default PETSc signal handling, since it can be confusing when the errors occur
  // not from within SLEPc/PETSc.
  PalacePetscCall(PetscPopSignalHandler());
}

void Finalize()
{
  PalacePetscCall(SlepcFinalize());
}

// Eigensolver base class methods.

SlepcEigenvalueSolver::SlepcEigenvalueSolver(int print) : print(print)
{
  sinvert = false;
  region = true;
  sigma = 0.0;
  gamma = delta = 1.0;

  opInv = nullptr;
  opProj = nullptr;
  opB = nullptr;

  B0 = nullptr;
  v0 = nullptr;

  cl_custom = false;
  q_min = 0.0;
  q_region = warm_start = first_restart_test = false;

  // SLEPc passes device arrays to the shell callbacks when the device is in use. SetSize
  // keeps the device flag, so the derived classes only need to size the workspace.
  x1.UseDevice(true);
  y1.UseDevice(true);
}

SlepcEigenvalueSolver::~SlepcEigenvalueSolver()
{
  PalacePetscCall(MatDestroy(&B0));
  PalacePetscCall(VecDestroy(&v0));
}

void SlepcEigenvalueSolver::SetOperators(const ComplexOperator &K, const ComplexOperator &M,
                                         EigenvalueSolver::ScaleType type)
{
  MFEM_ABORT("SetOperators not defined for base class SlepcEigenvalueSolver!");
}

void SlepcEigenvalueSolver::SetOperators(const ComplexOperator &K, const ComplexOperator &C,
                                         const ComplexOperator &M,
                                         EigenvalueSolver::ScaleType type)
{
  MFEM_ABORT("SetOperators not defined for base class SlepcEigenvalueSolver!");
}

void SlepcEigenvalueSolver::SetLinearSolver(ComplexKspSolver &ksp)
{
  opInv = &ksp;
}

void SlepcEigenvalueSolver::SetDivFreeProjector(const DivFreeSolver<ComplexVector> &divfree)
{
  opProj = &divfree;
}

void SlepcEigenvalueSolver::SetBMat(const Operator &B)
{
  opB = &B;
}

void SlepcEigenvalueSolver::SetShiftInvert(std::complex<double> s, bool precond)
{
  ST st = GetST();
  if (precond)
  {
    PalacePetscCall(STSetType(st, STPRECOND));
  }
  else
  {
    PalacePetscCall(STSetType(st, STSINVERT));
  }
  PalacePetscCall(STSetTransform(st, PETSC_TRUE));
  PalacePetscCall(STSetMatMode(st, ST_MATMODE_SHELL));
  sigma = s;  // Wait until solve time to call EPS/PEPSetTarget
  sinvert = true;
}

void SlepcEigenvalueSolver::SetOrthogonalization(bool mgs, bool cgs2)
{
  // The SLEPc default is CGS with refinement if needed.
  if (mgs || cgs2)
  {
    BV bv = GetBV();
    BVOrthogType type;
    BVOrthogRefineType refine;
    if (mgs)
    {
      type = BV_ORTHOG_MGS;
      refine = BV_ORTHOG_REFINE_NEVER;
    }
    else  // cgs2
    {
      type = BV_ORTHOG_CGS;
      refine = BV_ORTHOG_REFINE_ALWAYS;
    }
    // With refinement, a vector counts as linearly dependent (breakdown) when the second
    // pass reduces its norm below eta times that after the first one. With eta = 1, this
    // would flag almost every vector of a nearly invariant Krylov space, as after a warm
    // start: use SLEPc's default eta = 1/√2.
    PalacePetscCall(
        BVSetOrthogonalization(bv, type, refine, PETSC_DETERMINE, BV_ORTHOG_BLOCK_GS));
  }
}

void SlepcEigenvalueSolver::Customize()
{
  // Configure the KSP object for non-preconditioned spectral transformations.
  PetscBool precond;
  ST st = GetST();
  PalacePetscCall(
      PetscObjectTypeCompare(reinterpret_cast<PetscObject>(st), STPRECOND, &precond));
  if (!precond)
  {
    KSP ksp;
    PalacePetscCall(STGetKSP(st, &ksp));
    PalacePetscCall(KSPSetType(ksp, KSPPREONLY));
  }

  // Configure the region based on the given target if necessary.
  q_region = false;
  if (sinvert && region)
  {
    if (PetscImaginaryPart(sigma) == 0.0)
    {
      PetscReal sr = PetscRealPart(sigma);
      if (sr > 0.0)
      {
        ConfigureRG(GetRG(), sr / gamma, mfem::infinity(), -mfem::infinity(),
                    mfem::infinity());
      }
      else if (sr < 0.0)
      {
        ConfigureRG(GetRG(), -mfem::infinity(), sr / gamma, -mfem::infinity(),
                    mfem::infinity());
      }
    }
    else if (PetscRealPart(sigma) == 0.0)
    {
      PetscReal si = PetscImaginaryPart(sigma);
      if (si > 0.0 && q_min > 0.5)
      {
        ConfigureQualityFactorRegion(GetRG(), si / gamma, q_min);
        q_region = true;
      }
      else if (si > 0.0)
      {
        ConfigureRG(GetRG(), -mfem::infinity(), mfem::infinity(), si / gamma,
                    mfem::infinity());
      }
      else if (si < 0.0)
      {
        ConfigureRG(GetRG(), -mfem::infinity(), mfem::infinity(), -mfem::infinity(),
                    si / gamma);
      }
    }
    else
    {
      MFEM_ABORT("Shift-and-invert with general complex eigenvalue target is unsupported!");
    }
  }
}

PetscReal SlepcEigenvalueSolver::GetEigenvectorNorm(const ComplexVector &x,
                                                    ComplexVector &Bx) const
{
  if (opB)
  {
    return linalg::Norml2(GetComm(), x, *opB, Bx);
  }
  else
  {
    return linalg::Norml2(GetComm(), x);
  }
}

PetscReal SlepcEigenvalueSolver::GetError(int i, EigenvalueSolver::ErrorType type) const
{
  switch (type)
  {
    case ErrorType::ABSOLUTE:
      return res.get()[i];
    case ErrorType::RELATIVE:
      return res.get()[i] / PetscAbsScalar(GetEigenvalue(i));
    case ErrorType::BACKWARD:
      return res.get()[i] / GetBackwardScaling(GetEigenvalue(i));
  }
  return 0.0;
}

void SlepcEigenvalueSolver::RescaleEigenvectors(int num_eig)
{
  res = std::make_unique<PetscReal[]>(num_eig);
  xscale = std::make_unique<PetscReal[]>(num_eig);
  for (int i = 0; i < num_eig; i++)
  {
    xscale.get()[i] = 0.0;
    GetEigenvector(i, x1);
    xscale.get()[i] = 1.0 / GetEigenvectorNorm(x1, y1);
    res.get()[i] =
        GetResidualNorm(GetEigenvalue(i), x1, y1) / linalg::Norml2(GetComm(), x1);
  }
}

// EPS specific methods.

SlepcEPSSolverBase::SlepcEPSSolverBase(MPI_Comm comm, int print, const std::string &prefix)
  : SlepcEigenvalueSolver(print)
{
  PalacePetscCall(EPSCreate(comm, &eps));
  PalacePetscCall(EPSSetOptionsPrefix(eps, prefix.c_str()));
  DS ds;
  PalacePetscCall(EPSGetDS(eps, &ds));
  PalacePetscCall(SynchronizeDS(ds));
  if (print > 0)
  {
    std::string opts = "-eps_monitor";
    if (print > 2)
    {
      opts.append(" -eps_view");
    }
    if (prefix.length() > 0)
    {
      PetscOptionsPrefixPush(nullptr, prefix.c_str());
    }
    PetscOptionsInsertString(nullptr, opts.c_str());
    if (prefix.length() > 0)
    {
      PetscOptionsPrefixPop(nullptr);
    }
  }
  A0 = A1 = nullptr;
  first_cycle_tol = lin_tol = 0.0;
  first_cycle_monitor = first_cycle = false;
}

SlepcEPSSolverBase::~SlepcEPSSolverBase()
{
  PalacePetscCall(EPSDestroy(&eps));
  PalacePetscCall(MatDestroy(&A0));
  PalacePetscCall(MatDestroy(&A1));
}

void SlepcEPSSolverBase::SetNumModes(int num_eig, int num_vec)
{
  PalacePetscCall(EPSSetDimensions(eps, num_eig, num_vec, PETSC_DEFAULT));
}

void SlepcEPSSolverBase::SetTol(PetscReal tol)
{
  PalacePetscCall(EPSSetTolerances(eps, tol, PETSC_DEFAULT));
  PalacePetscCall(EPSSetConvergenceTest(eps, EPS_CONV_REL));
  // PalacePetscCall(EPSSetTrackAll(eps, PETSC_TRUE));
  // PalacePetscCall(EPSSetTrueResidual(eps, PETSC_TRUE));
}

void SlepcEPSSolverBase::SetMaxIter(int max_it)
{
  PalacePetscCall(EPSSetTolerances(eps, PETSC_DEFAULT, max_it));
}

void SlepcEPSSolverBase::SetWhichEigenpairs(EigenvalueSolver::WhichType type)
{
  switch (type)
  {
    case WhichType::LARGEST_MAGNITUDE:
      PalacePetscCall(EPSSetWhichEigenpairs(eps, EPS_LARGEST_MAGNITUDE));
      region = false;
      break;
    case WhichType::SMALLEST_MAGNITUDE:
      PalacePetscCall(EPSSetWhichEigenpairs(eps, EPS_SMALLEST_MAGNITUDE));
      region = false;
      break;
    case WhichType::LARGEST_REAL:
      PalacePetscCall(EPSSetWhichEigenpairs(eps, EPS_LARGEST_REAL));
      break;
    case WhichType::SMALLEST_REAL:
      PalacePetscCall(EPSSetWhichEigenpairs(eps, EPS_SMALLEST_REAL));
      break;
    case WhichType::LARGEST_IMAGINARY:
      PalacePetscCall(EPSSetWhichEigenpairs(eps, EPS_LARGEST_IMAGINARY));
      break;
    case WhichType::SMALLEST_IMAGINARY:
      PalacePetscCall(EPSSetWhichEigenpairs(eps, EPS_SMALLEST_IMAGINARY));
      break;
    case WhichType::TARGET_MAGNITUDE:
      PalacePetscCall(EPSSetWhichEigenpairs(eps, EPS_TARGET_MAGNITUDE));
      region = false;
      break;
    case WhichType::TARGET_REAL:
      PalacePetscCall(EPSSetWhichEigenpairs(eps, EPS_TARGET_REAL));
      break;
    case WhichType::TARGET_IMAGINARY:
      PalacePetscCall(EPSSetWhichEigenpairs(eps, EPS_TARGET_IMAGINARY));
      break;
  }
}

void SlepcEPSSolverBase::SetProblemType(SlepcEigenvalueSolver::ProblemType type)
{
  switch (type)
  {
    case ProblemType::HERMITIAN:
      PalacePetscCall(EPSSetProblemType(eps, EPS_HEP));
      break;
    case ProblemType::NON_HERMITIAN:
      PalacePetscCall(EPSSetProblemType(eps, EPS_NHEP));
      break;
    case ProblemType::GEN_HERMITIAN:
      PalacePetscCall(EPSSetProblemType(eps, EPS_GHEP));
      break;
    case ProblemType::GEN_INDEFINITE:
      PalacePetscCall(EPSSetProblemType(eps, EPS_GHIEP));
      break;
    case ProblemType::GEN_NON_HERMITIAN:
      PalacePetscCall(EPSSetProblemType(eps, EPS_GNHEP));
      // PalacePetscCall(EPSSetProblemType(eps, EPS_PGNHEP));  // If B is SPD
      break;
    case ProblemType::HYPERBOLIC:
    case ProblemType::GYROSCOPIC:
    case ProblemType::GENERAL:
      MFEM_ABORT("Problem type not implemented!");
      break;
  }
}

void SlepcEPSSolverBase::SetType(SlepcEigenvalueSolver::Type type)
{
  switch (type)
  {
    case Type::KRYLOVSCHUR:
      PalacePetscCall(EPSSetType(eps, EPSKRYLOVSCHUR));
      break;
    case Type::POWER:
      PalacePetscCall(EPSSetType(eps, EPSPOWER));
      break;
    case Type::SUBSPACE:
      PalacePetscCall(EPSSetType(eps, EPSSUBSPACE));
      break;
    case Type::JD:
      PalacePetscCall(EPSSetType(eps, EPSJD));
      region = false;
      break;
    case Type::TOAR:
    case Type::STOAR:
    case Type::QARNOLDI:
    case Type::SLP:
    case Type::NLEIGS:
      MFEM_ABORT("Eigenvalue solver type not implemented!");
      break;
  }
}

void SlepcEPSSolverBase::SetInitialSpace(const ComplexVector &v)
{
  MFEM_VERIFY(
      A0 && A1,
      "Must call SetOperators before using SetInitialSpace for SLEPc eigenvalue solver!");
  if (!v0)
  {
    PalacePetscCall(MatCreateVecs(A0, nullptr, &v0));
  }
  PalacePetscCall(ToPetscVec(v, v0));
  Vec is[1] = {v0};
  PalacePetscCall(EPSSetInitialSpace(eps, 1, is));
}

void SlepcEPSSolverBase::Customize()
{
  SlepcEigenvalueSolver::Customize();
  PalacePetscCall(EPSSetTarget(eps, sigma / gamma));
  if (!cl_custom)
  {
    PalacePetscCall(EPSSetFromOptions(eps));
    if (print > 0)
    {
      PetscOptionsView(nullptr, PETSC_VIEWER_STDOUT_(GetComm()));
      Mpi::Print(GetComm(), "\n");
    }
    cl_custom = true;
  }
}

void SlepcEPSSolverBase::EndFirstCycle()
{
  if (first_cycle)
  {
    opInv->SetRelTol(lin_tol);
    first_cycle = false;
  }
}

int SlepcEPSSolverBase::Solve()
{
  MFEM_VERIFY(A0 && A1 && opInv, "Operators are not set for SlepcEPSSolverBase!");

  // Tighten the linear solver tolerance for the first Krylov cycle: a monitor restores it
  // after the first restart.
  lin_tol = opInv->GetRelTol();
  first_cycle = (first_cycle_tol > 0.0 && first_cycle_tol < lin_tol);
  if (first_cycle)
  {
    if (!first_cycle_monitor)
    {
      PalacePetscCall(EPSMonitorSet(eps, __eps_first_cycle_monitor, (void *)this, nullptr));
      first_cycle_monitor = true;
    }
    opInv->SetRelTol(first_cycle_tol);
    if (print > 0)
    {
      Mpi::Print(GetComm(), " Linear solver tolerance {:.3e} for the first Krylov cycle\n",
                 first_cycle_tol);
    }
  }

  // Solve the eigenvalue problem. For damped modes, the eigenvalue error can be 10 to 40
  // times SLEPc's error estimate when the estimate is close to the tolerance. A
  // warm-started solve can accept eigenpairs at its first restart, without the history of
  // decreasing estimates which a cold solve has, and the quality factor region removes the
  // strongly damped Ritz values which otherwise often delay it: with the region, a
  // warm-started solve accepts an eigenpair at its first restart only if its error
  // estimate is below a tenth of the tolerance.
  PetscInt num_conv;
  Customize();
  const bool test = q_region && warm_start;
  if (test)
  {
    PalacePetscCall(
        EPSSetConvergenceTestFunction(eps, __eps_first_restart_test, nullptr, nullptr));
  }
  else if (first_restart_test)
  {
    PalacePetscCall(EPSSetConvergenceTest(eps, EPS_CONV_REL));
  }
  first_restart_test = test;
  final_basis.clear();
  final_basis_blocks = 0;
  final_n = 0;
  PalacePetscCall(
      EPSSetStoppingTestFunction(eps, __eps_stopping_save_basis, (void *)this, nullptr));
  PalacePetscCall(EPSSolve(eps));
  EndFirstCycle();
  PalacePetscCall(EPSGetConverged(eps, &num_conv));
  if (print > 0)
  {
    Mpi::Print(GetComm(), "\n");
    PalacePetscCall(EPSConvergedReasonView(eps, PETSC_VIEWER_STDOUT_(GetComm())));
    Mpi::Print(GetComm(),
               " Total number of linear systems solved: {:d}\n"
               " Total number of linear solver iterations: {:d}\n",
               opInv->NumTotalMult(), opInv->NumTotalMultIterations());
  }

  // Compute and store the eigenpair residuals.
  RescaleEigenvectors(num_conv);
  return static_cast<int>(num_conv);
}

void SlepcEPSSolverBase::SaveFinalBasis(BV bv, PetscInt n)
{
  final_basis.clear();
  final_basis_blocks = 0;
  if (!opK || !opM)
  {
    return;
  }
  PetscInt m;
  PalacePetscCall(BVGetSizes(bv, nullptr, nullptr, &m));
  const int height = opK->Height();
  for (PetscInt j = 0; j <= n && j < m; j++)
  {
    Vec v;
    PetscInt nloc;
    PalacePetscCall(BVGetColumn(bv, j, &v));
    PalacePetscCall(VecGetLocalSize(v, &nloc));
    const int nb = static_cast<int>(nloc / height);
    if (nb > 2)
    {
      // Rational terms: the projection would need their blocks too.
      PalacePetscCall(BVRestoreColumn(bv, j, &v));
      final_basis.clear();
      return;
    }
    for (int b = 0; b < nb; b++)
    {
      ComplexVector x(height);
      x.UseDevice(true);
      PalacePetscCall(FromPetscVec(v, x, b, nb));
      final_basis.push_back(std::move(x));
    }
    final_basis_blocks = nb;
    PalacePetscCall(BVRestoreColumn(bv, j, &v));
  }
}

void SlepcEPSSolverBase::SaveFinalRelation(EPS eps)
{
  final_T.clear();
  final_Q.clear();
  final_b.clear();
  final_n = 0;
  DS ds;
  DSType type;
  PetscInt n, ld;
  PalacePetscCall(EPSGetDS(eps, &ds));
  PalacePetscCall(DSGetType(ds, &type));
  if (std::string(type) != DSNHEP)
  {
    return;
  }
  PalacePetscCall(DSGetDimensions(ds, &n, nullptr, nullptr, nullptr));
  PalacePetscCall(DSGetLeadingDimension(ds, &ld));
  if (ld < n + 1)
  {
    return;
  }
  PetscScalar *pa, *pq;
  PalacePetscCall(DSGetArray(ds, DS_MAT_A, &pa));
  PalacePetscCall(DSGetArray(ds, DS_MAT_Q, &pq));
  final_T.resize(n * n);
  final_Q.resize(n * n);
  final_b.resize(n);
  for (PetscInt j = 0; j < n; j++)
  {
    for (PetscInt i = 0; i < n; i++)
    {
      final_T[i + n * j] = pa[i + ld * j];
      final_Q[i + n * j] = pq[i + ld * j];
    }
    final_b[j] = pa[n + ld * j];
  }
  PalacePetscCall(DSRestoreArray(ds, DS_MAT_A, &pa));
  PalacePetscCall(DSRestoreArray(ds, DS_MAT_Q, &pq));
  ST st;
  STType sttype;
  PetscScalar s;
  PalacePetscCall(EPSGetST(eps, &st));
  PalacePetscCall(STGetType(st, &sttype));
  PalacePetscCall(STGetShift(st, &s));
  final_sinvert = (std::string(sttype) == STSINVERT);
  final_shift = s;
  final_n = static_cast<int>(n);
}

std::vector<std::complex<double>>
SlepcEPSSolverBase::GetShiftInvertRitzValues(int num_conv, int &size) const
{
  size = 0;
  std::vector<std::complex<double>> out;
  const int n = final_n, nb = final_basis_blocks;
  if (n == 0 || nb < 1 || num_conv <= 0 ||
      static_cast<int>(final_basis.size()) < nb * (n + 1))
  {
    return out;
  }
  const bool quadratic = (nb == 2);
  const MPI_Comm comm = GetComm();
  auto bilinear = [](const ComplexVector &x, const ComplexVector &y)
  {
    const double rr = linalg::LocalDot(x.Real(), y.Real());
    const double ii = linalg::LocalDot(x.Imag(), y.Imag());
    const double ri = linalg::LocalDot(x.Real(), y.Imag());
    const double ir = linalg::LocalDot(x.Imag(), y.Real());
    return std::complex<double>(rr - ii, ri + ir);
  };

  // G(i, j) = vᵢᵀ Bₛ vⱼ and g(i) = vᵢᵀ Bₛ vₙ, with Bₛ v = [C v₁ + γ M v₂; γ M v₁] (or M v).
  std::vector<std::complex<double>> G(n * n), g(n);
  ComplexVector w1(final_basis[0].Size()), w2(final_basis[0].Size()),
      t(final_basis[0].Size());
  w1.UseDevice(true);
  w2.UseDevice(true);
  t.UseDevice(true);
  for (int j = 0; j <= n; j++)
  {
    const ComplexVector &x1 = final_basis[nb * j];
    if (quadratic)
    {
      const ComplexVector &x2 = final_basis[nb * j + 1];
      opM->Mult(x2, w1);
      w1 *= gamma;
      if (opC)
      {
        opC->Mult(x1, t);
        w1 += t;
      }
      opM->Mult(x1, w2);
      w2 *= gamma;
    }
    else
    {
      opM->Mult(x1, w1);
    }
    for (int i = 0; i < n; i++)
    {
      std::complex<double> v = bilinear(final_basis[nb * i], w1);
      if (quadratic)
      {
        v += bilinear(final_basis[nb * i + 1], w2);
      }
      if (j < n)
      {
        G[i + n * j] = v;
      }
      else
      {
        g[i] = v;
      }
    }
  }
  Mpi::GlobalSum(n * n, G.data(), comm);
  Mpi::GlobalSum(n, g.data(), comm);

  // H = Q T Qᴴ, hᵀ = bᵀ Qᴴ, and F = Vᵀ Bₛ Op V = G H + g hᵀ.
  std::vector<std::complex<double>> QT(n * n, 0.0), H(n * n, 0.0), h(n, 0.0), F(n * n);
  for (int j = 0; j < n; j++)
  {
    for (int k = 0; k <= j; k++)
    {
      for (int i = 0; i < n; i++)
      {
        QT[i + n * j] += final_Q[i + n * k] * final_T[k + n * j];
      }
    }
  }
  for (int j = 0; j < n; j++)
  {
    for (int k = 0; k < n; k++)
    {
      const std::complex<double> qc = std::conj(final_Q[j + n * k]);
      for (int i = 0; i < n; i++)
      {
        H[i + n * j] += QT[i + n * k] * qc;
      }
      h[j] += final_b[k] * qc;
    }
  }
  for (int j = 0; j < n; j++)
  {
    for (int i = 0; i < n; i++)
    {
      std::complex<double> s = g[i] * h[j];
      for (int k = 0; k < n; k++)
      {
        s += G[i + n * k] * H[k + n * j];
      }
      F[i + n * j] = s;
    }
  }

  // F z = θ G z by QZ on the first process, then λ = γ (σ + 1 / θ).
  int N = n;
  std::vector<std::complex<double>> lambda(N, 0.0);
  std::vector<int> finite(N, 0);
  if (Mpi::Root(comm))
  {
    std::vector<std::complex<double>> A(F), B(G), alpha(N), beta(N);
    char jobvl = 'N', jobvr = 'N';
    int one = 1, lwork = -1, info = 0;
    std::complex<double> wq, dummy;
    std::vector<double> rwork(8 * N);
    zggev_(&jobvl, &jobvr, &N, A.data(), &N, B.data(), &N, alpha.data(), beta.data(),
           &dummy, &one, &dummy, &one, &wq, &lwork, rwork.data(), &info);
    lwork = static_cast<int>(wq.real());
    std::vector<std::complex<double>> work(lwork);
    zggev_(&jobvl, &jobvr, &N, A.data(), &N, B.data(), &N, alpha.data(), beta.data(),
           &dummy, &one, &dummy, &one, work.data(), &lwork, rwork.data(), &info);
    MFEM_VERIFY(info == 0, "zggev failed with info = " << info);
    for (int k = 0; k < N; k++)
    {
      if (std::abs(beta[k]) > 1.0e-14 * std::abs(alpha[k]) && std::abs(alpha[k]) > 0.0)
      {
        const std::complex<double> theta = alpha[k] / beta[k];
        lambda[k] = gamma * (final_sinvert ? final_shift + 1.0 / theta : theta);
        finite[k] = 1;
      }
    }
  }
  Mpi::Broadcast(N, lambda.data(), 0, comm);
  Mpi::Broadcast(N, finite.data(), 0, comm);
  size = n;

  std::vector<bool> used(N, false);
  for (int i = 0; i < num_conv; i++)
  {
    const std::complex<double> l = GetEigenvalue(i);
    int best = -1;
    for (int k = 0; k < N; k++)
    {
      if (finite[k] && !used[k] &&
          (best < 0 || std::abs(lambda[k] - l) < std::abs(lambda[best] - l)))
      {
        best = k;
      }
    }
    if (best < 0)
    {
      out.clear();
      return out;
    }
    used[best] = true;
    out.push_back(lambda[best]);
  }
  return out;
}

std::vector<std::complex<double>>
SlepcEPSSolverBase::GetFullSpaceRitzValues(int num_conv, int &size) const
{
  size = 0;
  std::vector<std::complex<double>> out;
  if (final_basis.empty() || num_conv <= 0)
  {
    return out;
  }
  const MPI_Comm comm = GetComm();

  // Orthonormalize the saved vectors (modified Gram-Schmidt, twice), dropping the dependent
  // ones.
  std::vector<ComplexVector> U;
  for (const auto &v : final_basis)
  {
    const double nv = linalg::Norml2(comm, v);
    if (nv == 0.0)
    {
      continue;
    }
    ComplexVector u(v);
    for (int pass = 0; pass < 2; pass++)
    {
      for (const auto &q : U)
      {
        u.AXPY(-linalg::Dot(comm, u, q), q);
      }
    }
    const double nu = linalg::Norml2(comm, u);
    if (nu > 1.0e-8 * nv)
    {
      u *= 1.0 / nu;
      U.push_back(std::move(u));
    }
  }
  const int m = static_cast<int>(U.size());
  size = m;

  // Bilinear projections Â(i, j) = uᵢᵀ A uⱼ of K, C, and M.
  auto bilinear = [](const ComplexVector &x, const ComplexVector &y)
  {
    const double rr = linalg::LocalDot(x.Real(), y.Real());
    const double ii = linalg::LocalDot(x.Imag(), y.Imag());
    const double ri = linalg::LocalDot(x.Real(), y.Imag());
    const double ir = linalg::LocalDot(x.Imag(), y.Real());
    return std::complex<double>(rr - ii, ri + ir);
  };
  std::vector<std::complex<double>> Kh(m * m), Ch(m * m, 0.0), Mh(m * m);
  ComplexVector w(U[0].Size());
  w.UseDevice(true);
  for (int j = 0; j < m; j++)
  {
    opK->Mult(U[j], w);
    for (int i = 0; i < m; i++)
    {
      Kh[i + m * j] = bilinear(U[i], w);
    }
    if (opC)
    {
      opC->Mult(U[j], w);
      for (int i = 0; i < m; i++)
      {
        Ch[i + m * j] = bilinear(U[i], w);
      }
    }
    opM->Mult(U[j], w);
    for (int i = 0; i < m; i++)
    {
      Mh[i + m * j] = bilinear(U[i], w);
    }
  }
  Mpi::GlobalSum(m * m, Kh.data(), comm);
  Mpi::GlobalSum(m * m, Ch.data(), comm);
  Mpi::GlobalSum(m * m, Mh.data(), comm);

  // The projected problem: (K̂ + λ Ĉ + λ² M̂) z = 0 through the linearization
  // [0 I; -K̂ -Ĉ] - λ [I 0; 0 M̂] for the quadratic problem, or K̂ z = μ M̂ z, solved by QZ
  // on the first process.
  const bool quadratic = (final_basis_blocks == 2);
  int N = quadratic ? 2 * m : m;
  std::vector<std::complex<double>> lambda(N, 0.0);
  std::vector<int> finite(N, 0);
  if (Mpi::Root(comm))
  {
    std::vector<std::complex<double>> A(N * N, 0.0), B(N * N, 0.0), alpha(N), beta(N);
    if (quadratic)
    {
      for (int i = 0; i < m; i++)
      {
        A[i + N * (m + i)] = 1.0;
        B[i + N * i] = 1.0;
        for (int j = 0; j < m; j++)
        {
          A[(m + i) + N * j] = -Kh[i + m * j];
          A[(m + i) + N * (m + j)] = -Ch[i + m * j];
          B[(m + i) + N * (m + j)] = Mh[i + m * j];
        }
      }
    }
    else
    {
      A = Kh;
      B = Mh;
    }
    char jobvl = 'N', jobvr = 'N';
    int one = 1, lwork = -1, info = 0;
    std::complex<double> wq, dummy;
    std::vector<double> rwork(8 * N);
    zggev_(&jobvl, &jobvr, &N, A.data(), &N, B.data(), &N, alpha.data(), beta.data(),
           &dummy, &one, &dummy, &one, &wq, &lwork, rwork.data(), &info);
    lwork = static_cast<int>(wq.real());
    std::vector<std::complex<double>> work(lwork);
    zggev_(&jobvl, &jobvr, &N, A.data(), &N, B.data(), &N, alpha.data(), beta.data(),
           &dummy, &one, &dummy, &one, work.data(), &lwork, rwork.data(), &info);
    MFEM_VERIFY(info == 0, "zggev failed with info = " << info);
    for (int k = 0; k < N; k++)
    {
      if (std::abs(beta[k]) > 1.0e-14 * std::abs(alpha[k]))
      {
        lambda[k] = alpha[k] / beta[k];
        finite[k] = 1;
      }
    }
  }
  Mpi::Broadcast(N, lambda.data(), 0, comm);
  Mpi::Broadcast(N, finite.data(), 0, comm);

  // Match each converged eigenvalue to the closest unused projected one.
  std::vector<bool> used(N, false);
  for (int i = 0; i < num_conv; i++)
  {
    const std::complex<double> l = GetEigenvalue(i);
    int best = -1;
    for (int k = 0; k < N; k++)
    {
      if (finite[k] && !used[k] &&
          (best < 0 || std::abs(lambda[k] - l) < std::abs(lambda[best] - l)))
      {
        best = k;
      }
    }
    if (best < 0)
    {
      out.clear();
      return out;
    }
    used[best] = true;
    out.push_back(lambda[best]);
  }
  return out;
}

int SlepcEPSSolverBase::GetNumIterations() const
{
  PetscInt num_it;
  PalacePetscCall(EPSGetIterationNumber(eps, &num_it));
  return static_cast<int>(num_it);
}

std::complex<double> SlepcEPSSolverBase::GetEigenvalue(int i) const
{
  PetscScalar l;
  PalacePetscCall(EPSGetEigenvalue(eps, i, &l, nullptr));
  return l * gamma;
}

void SlepcEPSSolverBase::GetEigenvector(int i, ComplexVector &x) const
{
  MFEM_VERIFY(
      v0,
      "Must call SetOperators before using GetEigenvector for SLEPc eigenvalue solver!");
  PalacePetscCall(EPSGetEigenvector(eps, i, v0, nullptr));
  PalacePetscCall(FromPetscVec(v0, x));
  if (xscale.get()[i] > 0.0)
  {
    x *= xscale.get()[i];
  }
}

BV SlepcEPSSolverBase::GetBV() const
{
  BV bv;
  PalacePetscCall(EPSGetBV(eps, &bv));
  return bv;
}

ST SlepcEPSSolverBase::GetST() const
{
  ST st;
  PalacePetscCall(EPSGetST(eps, &st));
  return st;
}

RG SlepcEPSSolverBase::GetRG() const
{
  RG rg;
  PalacePetscCall(EPSGetRG(eps, &rg));
  return rg;
}

SlepcEPSSolver::SlepcEPSSolver(MPI_Comm comm, int print, const std::string &prefix)
  : SlepcEPSSolverBase(comm, print, prefix)
{
  opK = opM = nullptr;
  normK = normM = 0.0;
}

void SlepcEPSSolver::SetOperators(const ComplexOperator &K, const ComplexOperator &M,
                                  EigenvalueSolver::ScaleType type)
{
  // Construct shell matrices for the scaled operators which define the generalized
  // eigenvalue problem.
  const bool first = (opK == nullptr);
  opK = &K;
  opM = &M;

  if (first)
  {
    const PetscInt n = opK->Height();
    PalacePetscCall(
        MatCreateShell(GetComm(), n, n, PETSC_DECIDE, PETSC_DECIDE, (void *)this, &A0));
    PalacePetscCall(
        MatCreateShell(GetComm(), n, n, PETSC_DECIDE, PETSC_DECIDE, (void *)this, &A1));
    PalacePetscCall(
        MatShellSetOperation(A0, MATOP_MULT, (void (*)(void))__mat_apply_EPS_A0));
    PalacePetscCall(
        MatShellSetOperation(A1, MATOP_MULT, (void (*)(void))__mat_apply_EPS_A1));
    PalacePetscCall(MatShellSetVecType(A0, PetscVecType()));
    PalacePetscCall(MatShellSetVecType(A1, PetscVecType()));
    PalacePetscCall(EPSSetOperators(eps, A0, A1));
  }

  if (first && type != ScaleType::NONE)
  {
    normK = linalg::SpectralNorm(GetComm(), *opK, opK->IsReal());
    normM = linalg::SpectralNorm(GetComm(), *opM, opM->IsReal());
    MFEM_VERIFY(normK >= 0.0 && normM >= 0.0, "Invalid matrix norms for EPS scaling!");
    if (normK > 0 && normM > 0.0)
    {
      gamma = normK / normM;  // Store γ² for linear problem
      delta = 2.0 / normK;
    }
  }

  // Set up workspace.
  if (!v0)
  {
    PalacePetscCall(MatCreateVecs(A0, nullptr, &v0));
  }
  x1.SetSize(opK->Height());
  y1.SetSize(opK->Height());

  // Configure linear solver for generalized problem or spectral transformation. This also
  // allows use of the divergence-free projector as a linear solve side-effect.
  if (first)
  {
    ConfigurePCShell(GetST(), (void *)this, __pc_apply_EPS);
  }
}

void SlepcEPSSolver::SetBMat(const Operator &B)
{
  SlepcEigenvalueSolver::SetBMat(B);

  const PetscInt n = B.Height();
  PalacePetscCall(
      MatCreateShell(GetComm(), n, n, PETSC_DECIDE, PETSC_DECIDE, (void *)this, &B0));
  PalacePetscCall(MatShellSetOperation(B0, MATOP_MULT, (void (*)(void))__mat_apply_EPS_B));
  PalacePetscCall(MatShellSetVecType(B0, PetscVecType()));

  BV bv = GetBV();
  PalacePetscCall(BVSetMatrix(bv, B0, PETSC_FALSE));
}

PetscReal SlepcEPSSolver::GetResidualNorm(PetscScalar l, const ComplexVector &x,
                                          ComplexVector &r) const
{
  // Compute the i-th eigenpair residual: || (K - λ M) x ||₂ for eigenvalue λ.
  opK->Mult(x, r);
  opM->AddMult(x, r, -l);
  return linalg::Norml2(GetComm(), r);
}

PetscReal SlepcEPSSolver::GetBackwardScaling(PetscScalar l) const
{
  // Make sure not to use norms from scaling as this can be confusing if they are different.
  // Note that SLEPc typically uses ||.||∞, not the 2-norm.
  if (normK <= 0.0)
  {
    normK = linalg::SpectralNorm(GetComm(), *opK, opK->IsReal());
  }
  if (normM <= 0.0)
  {
    normM = linalg::SpectralNorm(GetComm(), *opM, opM->IsReal());
  }
  return normK + PetscAbsScalar(l) * normM;
}

SlepcPEPLinearSolver::SlepcPEPLinearSolver(MPI_Comm comm, int print,
                                           const std::string &prefix)
  : SlepcEPSSolverBase(comm, print, prefix)
{
  opK = opC = opM = nullptr;
  normK = normC = normM = 0.0;
  x2.UseDevice(true);
  y2.UseDevice(true);
}

void SlepcPEPLinearSolver::AddPoleTerms(const ComplexOperator &B,
                                        const std::vector<std::complex<double>> &poles,
                                        const std::vector<std::complex<double>> &coeffs)
{
  MFEM_VERIFY(!opK, "The rational terms of SlepcPEPLinearSolver must be added before its "
                    "problem (SetOperators)!");
  rational.Add(B, poles, coeffs);
  for (std::size_t j = 0; j < poles.size(); j++)
  {
    xa.emplace_back(B.Height()).UseDevice(true);
    ya.emplace_back(B.Height()).UseDevice(true);
  }
}

void SlepcPEPLinearSolver::SetOperators(const ComplexOperator &K, const ComplexOperator &M,
                                        EigenvalueSolver::ScaleType type)
{
  SetOperatorsImpl(K, nullptr, M, type);
}

void SlepcPEPLinearSolver::SetOperators(const ComplexOperator &K, const ComplexOperator &C,
                                        const ComplexOperator &M,
                                        EigenvalueSolver::ScaleType type)
{
  SetOperatorsImpl(K, &C, M, type);
}

void SlepcPEPLinearSolver::SetOperatorsImpl(const ComplexOperator &K,
                                            const ComplexOperator *C,
                                            const ComplexOperator &M,
                                            EigenvalueSolver::ScaleType type)
{
  // Construct shell matrices for the scaled linearized operators which define the block
  // eigenvalue problem: two blocks, and one more for each pole of the rational terms.
  const bool first = (opK == nullptr);
  opK = &K;
  opC = C;
  opM = &M;
  if (first)
  {
    const PetscInt n = (2 + static_cast<PetscInt>(xa.size())) * opK->Height();
    PalacePetscCall(
        MatCreateShell(GetComm(), n, n, PETSC_DECIDE, PETSC_DECIDE, (void *)this, &A0));
    PalacePetscCall(
        MatCreateShell(GetComm(), n, n, PETSC_DECIDE, PETSC_DECIDE, (void *)this, &A1));
    PalacePetscCall(
        MatShellSetOperation(A0, MATOP_MULT, (void (*)(void))__mat_apply_PEPLinear_L0));
    PalacePetscCall(
        MatShellSetOperation(A1, MATOP_MULT, (void (*)(void))__mat_apply_PEPLinear_L1));
    PalacePetscCall(MatShellSetVecType(A0, PetscVecType()));
    PalacePetscCall(MatShellSetVecType(A1, PetscVecType()));
    PalacePetscCall(EPSSetOperators(eps, A0, A1));
  }

  if (first && type != ScaleType::NONE)
  {
    normK = linalg::SpectralNorm(GetComm(), *opK, opK->IsReal());
    normC = opC ? linalg::SpectralNorm(GetComm(), *opC, opC->IsReal()) : 0.0;
    normM = linalg::SpectralNorm(GetComm(), *opM, opM->IsReal());
    MFEM_VERIFY(normK >= 0.0 && normC >= 0.0 && normM >= 0.0,
                "Invalid matrix norms for PEP scaling!");
    if (normK > 0 && normC >= 0.0 && normM > 0.0)
    {
      gamma = std::sqrt(normK / normM);
      delta = 2.0 / (normK + gamma * normC);
    }
  }

  // Set up workspace.
  if (!v0)
  {
    PalacePetscCall(MatCreateVecs(A0, nullptr, &v0));
  }
  x1.SetSize(opK->Height());
  x2.SetSize(opK->Height());
  y1.SetSize(opK->Height());
  y2.SetSize(opK->Height());

  // Configure linear solver.
  if (first)
  {
    ConfigurePCShell(GetST(), (void *)this, __pc_apply_PEPLinear);
  }
}

void SlepcPEPLinearSolver::SetBMat(const Operator &B)
{
  SlepcEigenvalueSolver::SetBMat(B);

  const PetscInt n = (2 + static_cast<PetscInt>(xa.size())) * B.Height();
  PalacePetscCall(
      MatCreateShell(GetComm(), n, n, PETSC_DECIDE, PETSC_DECIDE, (void *)this, &B0));
  PalacePetscCall(
      MatShellSetOperation(B0, MATOP_MULT, (void (*)(void))__mat_apply_PEPLinear_B));
  PalacePetscCall(MatShellSetVecType(B0, PetscVecType()));

  BV bv = GetBV();
  PalacePetscCall(BVSetMatrix(bv, B0, PETSC_FALSE));
}

void SlepcPEPLinearSolver::SetInitialSpace(const ComplexVector &v)
{
  MFEM_VERIFY(
      A0 && A1,
      "Must call SetOperators before using SetInitialSpace for SLEPc eigenvalue solver!");
  if (!v0)
  {
    PalacePetscCall(MatCreateVecs(A0, nullptr, &v0));
  }
  // The start is y = [v; 0; 0 ...]: v0 also holds the last extracted eigenvector, so every
  // block is written (with write access, the values not written are undefined).
  ComplexVector zero(v.Size());
  zero.UseDevice(true);
  zero = 0.0;
  for (auto &a : ya)
  {
    a = 0.0;
  }
  PalacePetscCall(ToPetscVec(v, zero, v0, &ya));
  Vec is[1] = {v0};
  PalacePetscCall(EPSSetInitialSpace(eps, 1, is));
}

void SlepcPEPLinearSolver::SetInitialSpaceBlocks(const ComplexVector &v,
                                                 const ComplexVector &v_lambda)
{
  MFEM_VERIFY(A0 && A1, "Must call SetOperators before using SetInitialSpaceBlocks for "
                        "SLEPc eigenvalue solver!");
  if (!v0)
  {
    PalacePetscCall(MatCreateVecs(A0, nullptr, &v0));
  }
  // The second block of the eigenvectors of the linearization is (λ / γ) x. The auxiliary
  // blocks of the pole terms, λ² x / (γ (λ - pⱼ)), are not known for a combination of
  // eigenvectors: they start at zero, as in SetInitialSpace (every block is written).
  ComplexVector v2(v_lambda);
  v2 *= 1.0 / gamma;
  for (auto &a : ya)
  {
    a = 0.0;
  }
  PalacePetscCall(ToPetscVec(v, v2, v0, &ya));
  Vec is[1] = {v0};
  PalacePetscCall(EPSSetInitialSpace(eps, 1, is));
}

int SlepcPEPLinearSolver::Solve()
{
  rational.CheckShift(sinvert, sigma);
  return SlepcEPSSolverBase::Solve();
}

void SlepcPEPLinearSolver::GetEigenvector(int i, ComplexVector &x) const
{
  // Select the most accurate x for y = [x₁; x₂] from the linearized eigenvalue problem. Or,
  // just take x = x₁.
  MFEM_VERIFY(
      v0,
      "Must call SetOperators before using GetEigenvector for SLEPc eigenvalue solver!");
  PalacePetscCall(EPSGetEigenvector(eps, i, v0, nullptr));
  PalacePetscCall(FromPetscVec(v0, x, 0, 2 + static_cast<int>(xa.size())));
  if (xscale.get()[i] > 0.0)
  {
    x *= xscale.get()[i];
  }
}

PetscReal SlepcPEPLinearSolver::GetResidualNorm(PetscScalar l, const ComplexVector &x,
                                                ComplexVector &r) const
{
  // Compute the i-th eigenpair residual: || T(λ) x ||₂ = || (K + λ C + λ² M) x ||₂ for
  // eigenvalue λ, with every rational term (Σⱼ cⱼ λ² / (λ - pⱼ)) B x.
  opK->Mult(x, r);
  if (opC)
  {
    opC->AddMult(x, r, l);
  }
  opM->AddMult(x, r, l * l);
  rational.AddMult(
      x, [l](std::complex<double> c, std::complex<double> p)
      { return c * l * l / (l - p); }, r);
  return linalg::Norml2(GetComm(), r);
}

PetscReal SlepcPEPLinearSolver::GetBackwardScaling(PetscScalar l) const
{
  // Make sure not to use norms from scaling as this can be confusing if they are different.
  // Note that SLEPc typically uses ||.||∞, not the 2-norm.
  if (normK <= 0.0)
  {
    normK = linalg::SpectralNorm(GetComm(), *opK, opK->IsReal());
  }
  if (normC <= 0.0 && opC)
  {
    normC = linalg::SpectralNorm(GetComm(), *opC, opC->IsReal());
  }
  if (normM <= 0.0)
  {
    normM = linalg::SpectralNorm(GetComm(), *opM, opM->IsReal());
  }
  PetscReal t = PetscAbsScalar(l);
  return normK + t * normC + t * t * normM;
}

// PEP specific methods.

SlepcPEPSolverBase::SlepcPEPSolverBase(MPI_Comm comm, int print, const std::string &prefix)
  : SlepcEigenvalueSolver(print)
{
  PalacePetscCall(PEPCreate(comm, &pep));
  PalacePetscCall(PEPSetOptionsPrefix(pep, prefix.c_str()));
  DS ds;
  PalacePetscCall(PEPGetDS(pep, &ds));
  PalacePetscCall(SynchronizeDS(ds));
  if (print > 0)
  {
    std::string opts = "-pep_monitor";
    if (print > 2)
    {
      opts.append(" -pep_view");
    }
    if (prefix.length() > 0)
    {
      PetscOptionsPrefixPush(nullptr, prefix.c_str());
    }
    PetscOptionsInsertString(nullptr, opts.c_str());
    if (prefix.length() > 0)
    {
      PetscOptionsPrefixPop(nullptr);
    }
  }
  A0 = A1 = A2 = nullptr;
}

SlepcPEPSolverBase::~SlepcPEPSolverBase()
{
  PalacePetscCall(PEPDestroy(&pep));
  PalacePetscCall(MatDestroy(&A0));
  PalacePetscCall(MatDestroy(&A1));
  PalacePetscCall(MatDestroy(&A2));
}

void SlepcPEPSolverBase::SetNumModes(int num_eig, int num_vec)
{
  PalacePetscCall(PEPSetDimensions(pep, num_eig, num_vec, PETSC_DEFAULT));
}

void SlepcPEPSolverBase::SetTol(PetscReal tol)
{
  PalacePetscCall(PEPSetTolerances(pep, tol, PETSC_DEFAULT));
  PalacePetscCall(PEPSetConvergenceTest(pep, PEP_CONV_REL));
  // PalacePetscCall(PEPSetTrackAll(pep, PETSC_TRUE));
}

void SlepcPEPSolverBase::SetMaxIter(int max_it)
{
  PalacePetscCall(PEPSetTolerances(pep, PETSC_DEFAULT, max_it));
}

void SlepcPEPSolverBase::SetWhichEigenpairs(EigenvalueSolver::WhichType type)
{
  switch (type)
  {
    case WhichType::LARGEST_MAGNITUDE:
      PalacePetscCall(PEPSetWhichEigenpairs(pep, PEP_LARGEST_MAGNITUDE));
      region = false;
      break;
    case WhichType::SMALLEST_MAGNITUDE:
      PalacePetscCall(PEPSetWhichEigenpairs(pep, PEP_SMALLEST_MAGNITUDE));
      region = false;
      break;
    case WhichType::LARGEST_REAL:
      PalacePetscCall(PEPSetWhichEigenpairs(pep, PEP_LARGEST_REAL));
      break;
    case WhichType::SMALLEST_REAL:
      PalacePetscCall(PEPSetWhichEigenpairs(pep, PEP_SMALLEST_REAL));
      break;
    case WhichType::LARGEST_IMAGINARY:
      PalacePetscCall(PEPSetWhichEigenpairs(pep, PEP_LARGEST_IMAGINARY));
      break;
    case WhichType::SMALLEST_IMAGINARY:
      PalacePetscCall(PEPSetWhichEigenpairs(pep, PEP_SMALLEST_IMAGINARY));
      break;
    case WhichType::TARGET_MAGNITUDE:
      PalacePetscCall(PEPSetWhichEigenpairs(pep, PEP_TARGET_MAGNITUDE));
      region = false;
      break;
    case WhichType::TARGET_REAL:
      PalacePetscCall(PEPSetWhichEigenpairs(pep, PEP_TARGET_REAL));
      break;
    case WhichType::TARGET_IMAGINARY:
      PalacePetscCall(PEPSetWhichEigenpairs(pep, PEP_TARGET_IMAGINARY));
      break;
  }
}

void SlepcPEPSolverBase::SetProblemType(SlepcEigenvalueSolver::ProblemType type)
{
  switch (type)
  {
    case ProblemType::HERMITIAN:
    case ProblemType::GEN_HERMITIAN:
      PalacePetscCall(PEPSetProblemType(pep, PEP_HERMITIAN));
      break;
    case ProblemType::NON_HERMITIAN:
    case ProblemType::GEN_INDEFINITE:
    case ProblemType::GEN_NON_HERMITIAN:
    case ProblemType::GENERAL:
      PalacePetscCall(PEPSetProblemType(pep, PEP_GENERAL));
      break;
    case ProblemType::HYPERBOLIC:
      PalacePetscCall(PEPSetProblemType(pep, PEP_HYPERBOLIC));
      break;
    case ProblemType::GYROSCOPIC:
      PalacePetscCall(PEPSetProblemType(pep, PEP_GYROSCOPIC));
      break;
  }
}

void SlepcPEPSolverBase::SetType(SlepcEigenvalueSolver::Type type)
{
  switch (type)
  {
    case Type::TOAR:
      PalacePetscCall(PEPSetType(pep, PEPTOAR));
      break;
    case Type::STOAR:
      PalacePetscCall(PEPSetType(pep, PEPSTOAR));
      break;
    case Type::QARNOLDI:
      PalacePetscCall(PEPSetType(pep, PEPQARNOLDI));
      break;
    case Type::JD:
      PalacePetscCall(PEPSetType(pep, PEPJD));
      region = false;
      break;
    case Type::KRYLOVSCHUR:
    case Type::POWER:
    case Type::SUBSPACE:
    case Type::SLP:
    case Type::NLEIGS:
      MFEM_ABORT("Eigenvalue solver type not implemented!");
      break;
  }
}

void SlepcPEPSolverBase::SetInitialSpace(const ComplexVector &v)
{
  MFEM_VERIFY(
      A0 && A1 && A2,
      "Must call SetOperators before using SetInitialSpace for SLEPc eigenvalue solver!");
  if (!v0)
  {
    PalacePetscCall(MatCreateVecs(A0, nullptr, &v0));
  }
  PalacePetscCall(ToPetscVec(v, v0));
  Vec is[1] = {v0};
  PalacePetscCall(PEPSetInitialSpace(pep, 1, is));
}

void SlepcPEPSolverBase::Customize()
{
  SlepcEigenvalueSolver::Customize();
  PalacePetscCall(PEPSetTarget(pep, sigma / gamma));
  if (!cl_custom)
  {
    PalacePetscCall(PEPSetFromOptions(pep));
    if (print > 0)
    {
      PetscOptionsView(nullptr, PETSC_VIEWER_STDOUT_(GetComm()));
      Mpi::Print(GetComm(), "\n");
    }
    cl_custom = true;
  }
}

int SlepcPEPSolverBase::Solve()
{
  MFEM_VERIFY(A0 && A1 && A2 && opInv, "Operators are not set for SlepcPEPSolverBase!");

  // Solve the eigenvalue problem.
  PetscInt num_conv;
  Customize();
  PalacePetscCall(PEPSolve(pep));
  PalacePetscCall(PEPGetConverged(pep, &num_conv));
  if (print > 0)
  {
    Mpi::Print(GetComm(), "\n");
    PalacePetscCall(PEPConvergedReasonView(pep, PETSC_VIEWER_STDOUT_(GetComm())));
    Mpi::Print(GetComm(),
               " Total number of linear systems solved: {:d}\n"
               " Total number of linear solver iterations: {:d}\n",
               opInv->NumTotalMult(), opInv->NumTotalMultIterations());
  }

  // Compute and store the eigenpair residuals.
  RescaleEigenvectors(num_conv);
  return static_cast<int>(num_conv);
}

std::complex<double> SlepcPEPSolverBase::GetEigenvalue(int i) const
{
  PetscScalar l;
  PalacePetscCall(PEPGetEigenpair(pep, i, &l, nullptr, nullptr, nullptr));
  return l * gamma;
}

void SlepcPEPSolverBase::GetEigenvector(int i, ComplexVector &x) const
{
  MFEM_VERIFY(
      v0,
      "Must call SetOperators before using GetEigenvector for SLEPc eigenvalue solver!");
  PalacePetscCall(PEPGetEigenpair(pep, i, nullptr, nullptr, v0, nullptr));
  PalacePetscCall(FromPetscVec(v0, x));
  if (xscale.get()[i] > 0.0)
  {
    x *= xscale.get()[i];
  }
}

BV SlepcPEPSolverBase::GetBV() const
{
  BV bv;
  PalacePetscCall(PEPGetBV(pep, &bv));
  return bv;
}

ST SlepcPEPSolverBase::GetST() const
{
  ST st;
  PalacePetscCall(PEPGetST(pep, &st));
  return st;
}

RG SlepcPEPSolverBase::GetRG() const
{
  RG rg;
  PalacePetscCall(PEPGetRG(pep, &rg));
  return rg;
}

SlepcPEPSolver::SlepcPEPSolver(MPI_Comm comm, int print, const std::string &prefix)
  : SlepcPEPSolverBase(comm, print, prefix)
{
  opK = opC = opM = nullptr;
  normK = normC = normM = 0.0;
}

void SlepcPEPSolver::SetOperators(const ComplexOperator &K, const ComplexOperator &C,
                                  const ComplexOperator &M,
                                  EigenvalueSolver::ScaleType type)
{
  // Construct shell matrices for the scaled operators which define the quadratic polynomial
  // eigenvalue problem.
  const bool first = (opK == nullptr);
  opK = &K;
  opC = &C;
  opM = &M;

  if (first)
  {
    const PetscInt n = opK->Height();
    PalacePetscCall(
        MatCreateShell(GetComm(), n, n, PETSC_DECIDE, PETSC_DECIDE, (void *)this, &A0));
    PalacePetscCall(
        MatCreateShell(GetComm(), n, n, PETSC_DECIDE, PETSC_DECIDE, (void *)this, &A1));
    PalacePetscCall(
        MatCreateShell(GetComm(), n, n, PETSC_DECIDE, PETSC_DECIDE, (void *)this, &A2));
    PalacePetscCall(
        MatShellSetOperation(A0, MATOP_MULT, (void (*)(void))__mat_apply_PEP_A0));
    PalacePetscCall(
        MatShellSetOperation(A1, MATOP_MULT, (void (*)(void))__mat_apply_PEP_A1));
    PalacePetscCall(
        MatShellSetOperation(A2, MATOP_MULT, (void (*)(void))__mat_apply_PEP_A2));
    PalacePetscCall(MatShellSetVecType(A0, PetscVecType()));
    PalacePetscCall(MatShellSetVecType(A1, PetscVecType()));
    PalacePetscCall(MatShellSetVecType(A2, PetscVecType()));
    Mat A[3] = {A0, A1, A2};
    PalacePetscCall(PEPSetOperators(pep, 3, A));
  }

  if (first && type != ScaleType::NONE)
  {
    normK = linalg::SpectralNorm(GetComm(), *opK, opK->IsReal());
    normC = linalg::SpectralNorm(GetComm(), *opC, opC->IsReal());
    normM = linalg::SpectralNorm(GetComm(), *opM, opM->IsReal());
    MFEM_VERIFY(normK >= 0.0 && normC >= 0.0 && normM >= 0.0,
                "Invalid matrix norms for PEP scaling!");
    if (normK > 0 && normC >= 0.0 && normM > 0.0)
    {
      gamma = std::sqrt(normK / normM);
      delta = 2.0 / (normK + gamma * normC);
    }
  }

  // Set up workspace.
  if (!v0)
  {
    PalacePetscCall(MatCreateVecs(A0, nullptr, &v0));
  }
  x1.SetSize(opK->Height());
  y1.SetSize(opK->Height());

  // Configure linear solver.
  if (first)
  {
    ConfigurePCShell(GetST(), (void *)this, __pc_apply_PEP);
  }
}

void SlepcPEPSolver::SetBMat(const Operator &B)
{
  SlepcEigenvalueSolver::SetBMat(B);

  const PetscInt n = B.Height();
  PalacePetscCall(
      MatCreateShell(GetComm(), n, n, PETSC_DECIDE, PETSC_DECIDE, (void *)this, &B0));
  PalacePetscCall(MatShellSetOperation(B0, MATOP_MULT, (void (*)(void))__mat_apply_PEP_B));
  PalacePetscCall(MatShellSetVecType(B0, PetscVecType()));

  BV bv = GetBV();
  PalacePetscCall(BVSetMatrix(bv, B0, PETSC_FALSE));
}

PetscReal SlepcPEPSolver::GetResidualNorm(PetscScalar l, const ComplexVector &x,
                                          ComplexVector &r) const
{
  // Compute the i-th eigenpair residual: || P(λ) x ||₂ = || (K + λ C + λ² M) x ||₂ for
  // eigenvalue λ.
  opK->Mult(x, r);
  if (opC)
  {
    opC->AddMult(x, r, l);
  }
  opM->AddMult(x, r, l * l);
  return linalg::Norml2(GetComm(), r);
}

PetscReal SlepcPEPSolver::GetBackwardScaling(PetscScalar l) const
{
  // Make sure not to use norms from scaling as this can be confusing if they are different.
  // Note that SLEPc typically uses ||.||∞, not Frobenius.
  if (normK <= 0.0)
  {
    normK = linalg::SpectralNorm(GetComm(), *opK, opK->IsReal());
  }
  if (normC <= 0.0 && opC)
  {
    normC = linalg::SpectralNorm(GetComm(), *opC, opC->IsReal());
  }
  if (normM <= 0.0)
  {
    normM = linalg::SpectralNorm(GetComm(), *opM, opM->IsReal());
  }
  PetscReal t = PetscAbsScalar(l);
  return normK + t * normC + t * t * normM;
}

// NEP specific methods.

SlepcNEPSolverBase::SlepcNEPSolverBase(MPI_Comm comm, int print, const std::string &prefix)
  : SlepcEigenvalueSolver(print)
{
  PalacePetscCall(NEPCreate(comm, &nep));
  PalacePetscCall(NEPSetOptionsPrefix(nep, prefix.c_str()));
  DS ds;
  PalacePetscCall(NEPGetDS(nep, &ds));
  PalacePetscCall(SynchronizeDS(ds));
  if (print > 0)
  {
    std::string opts = "-nep_monitor";
    if (print > 2)
    {
      opts.append(" -nep_view");
    }
    if (prefix.length() > 0)
    {
      PetscOptionsPrefixPush(nullptr, prefix.c_str());
    }
    PetscOptionsInsertString(nullptr, opts.c_str());
    if (prefix.length() > 0)
    {
      PetscOptionsPrefixPop(nullptr);
    }
  }
  A = J = nullptr;
}

SlepcNEPSolverBase::~SlepcNEPSolverBase()
{
  PalacePetscCall(NEPDestroy(&nep));
  PalacePetscCall(MatDestroy(&A));
  PalacePetscCall(MatDestroy(&J));
}

void SlepcNEPSolverBase::SetNumModes(int num_eig, int num_vec)
{
  PalacePetscCall(NEPSetDimensions(nep, num_eig, num_vec, PETSC_DEFAULT));
}

void SlepcNEPSolverBase::SetTol(PetscReal tol)
{
  PalacePetscCall(NEPSetTolerances(nep, tol, PETSC_DEFAULT));
  PalacePetscCall(NEPSetConvergenceTest(nep, NEP_CONV_REL));
}

void SlepcNEPSolverBase::SetMaxIter(int max_it)
{
  PalacePetscCall(NEPSetTolerances(nep, PETSC_DEFAULT, max_it));
}

void SlepcNEPSolverBase::SetShiftInvert(std::complex<double> s, bool precond)
{
  sigma = s;  // Wait until solve time to call NEPSetTarget
  sinvert = false;
}

void SlepcNEPSolverBase::SetWhichEigenpairs(EigenvalueSolver::WhichType type)
{
  switch (type)
  {
    case WhichType::LARGEST_MAGNITUDE:
      PalacePetscCall(NEPSetWhichEigenpairs(nep, NEP_LARGEST_MAGNITUDE));
      region = false;
      break;
    case WhichType::SMALLEST_MAGNITUDE:
      PalacePetscCall(NEPSetWhichEigenpairs(nep, NEP_SMALLEST_MAGNITUDE));
      region = false;
      break;
    case WhichType::LARGEST_REAL:
      PalacePetscCall(NEPSetWhichEigenpairs(nep, NEP_LARGEST_REAL));
      break;
    case WhichType::SMALLEST_REAL:
      PalacePetscCall(NEPSetWhichEigenpairs(nep, NEP_SMALLEST_REAL));
      break;
    case WhichType::LARGEST_IMAGINARY:
      PalacePetscCall(NEPSetWhichEigenpairs(nep, NEP_LARGEST_IMAGINARY));
      break;
    case WhichType::SMALLEST_IMAGINARY:
      PalacePetscCall(NEPSetWhichEigenpairs(nep, NEP_SMALLEST_IMAGINARY));
      break;
    case WhichType::TARGET_MAGNITUDE:
      PalacePetscCall(NEPSetWhichEigenpairs(nep, NEP_TARGET_MAGNITUDE));
      region = false;
      break;
    case WhichType::TARGET_REAL:
      PalacePetscCall(NEPSetWhichEigenpairs(nep, NEP_TARGET_REAL));
      break;
    case WhichType::TARGET_IMAGINARY:
      PalacePetscCall(NEPSetWhichEigenpairs(nep, NEP_TARGET_IMAGINARY));
      break;
  }
}

void SlepcNEPSolverBase::SetProblemType(SlepcEigenvalueSolver::ProblemType type)
{
  switch (type)
  {
    case ProblemType::GENERAL:
      PalacePetscCall(NEPSetProblemType(nep, NEP_GENERAL));
      break;
    case ProblemType::HERMITIAN:
    case ProblemType::GEN_HERMITIAN:
    case ProblemType::NON_HERMITIAN:
    case ProblemType::GEN_INDEFINITE:
    case ProblemType::GEN_NON_HERMITIAN:
    case ProblemType::HYPERBOLIC:
    case ProblemType::GYROSCOPIC:
      MFEM_ABORT("Problem type not implemented!");
      break;
  }
}

void SlepcNEPSolverBase::SetType(SlepcEigenvalueSolver::Type type)
{
  switch (type)
  {
    case Type::SLP:
      PalacePetscCall(NEPSetType(nep, NEPSLP));
      break;
    case Type::NLEIGS:
    case Type::KRYLOVSCHUR:
    case Type::POWER:
    case Type::SUBSPACE:
    case Type::JD:
    case Type::TOAR:
    case Type::STOAR:
    case Type::QARNOLDI:
      MFEM_ABORT("Eigenvalue solver type not implemented!");
      break;
  }
}

void SlepcNEPSolverBase::SetInitialSpace(const ComplexVector &v)
{
  MFEM_VERIFY(
      A && J,
      "Must call SetOperators before using SetInitialSpace for SLEPc eigenvalue solver!");
  if (!v0)
  {
    PalacePetscCall(MatCreateVecs(A, nullptr, &v0));
  }
  PalacePetscCall(ToPetscVec(v, v0));
  Vec is[1] = {v0};
  PalacePetscCall(NEPSetInitialSpace(nep, 1, is));
}

void SlepcNEPSolverBase::Customize()
{
  // Configure the region based on the given target if necessary.
  PalacePetscCall(NEPSetTarget(nep, sigma));
  if (!cl_custom)
  {
    PalacePetscCall(NEPSetFromOptions(nep));
    if (print > 0)
    {
      PetscOptionsView(nullptr, PETSC_VIEWER_STDOUT_(GetComm()));
      Mpi::Print(GetComm(), "\n");
    }
    cl_custom = true;
  }
}

int SlepcNEPSolverBase::Solve()
{
  MFEM_VERIFY(A && J && opInv, "Operators are not set for SlepcNEPSolverBase!");

  // Solve the eigenvalue problem.
  perm.reset();
  PetscInt num_conv;
  Customize();
  PalacePetscCall(NEPSolve(nep));
  PalacePetscCall(NEPGetConverged(nep, &num_conv));
  if (print > 0)
  {
    Mpi::Print(GetComm(), "\n");
    PalacePetscCall(NEPConvergedReasonView(nep, PETSC_VIEWER_STDOUT_(GetComm())));
    Mpi::Print(GetComm(),
               " Total number of linear systems solved: {:d}\n"
               " Total number of linear solver iterations: {:d}\n",
               opInv->NumTotalMult(), opInv->NumTotalMultIterations());
  }

  // Compute and store the ordered eigenpair residuals.
  const int nev = static_cast<int>(num_conv);
  perm = std::make_unique<int[]>(nev);
  std::vector<std::complex<double>> eig(nev);
  for (int i = 0; i < nev; i++)
  {
    PetscScalar l;
    PalacePetscCall(NEPGetEigenpair(nep, i, &l, nullptr, nullptr, nullptr));
    eig[i] = l;
    perm[i] = i;
  }
  // Sort by ascending imaginary component.
  std::sort(perm.get(), perm.get() + nev,
            [&eig](auto l, auto r) { return eig[l].imag() < eig[r].imag(); });
  RescaleEigenvectors(nev);
  return nev;
}

std::complex<double> SlepcNEPSolverBase::GetEigenvalue(int i) const
{
  PetscScalar l;
  const int &j = perm.get()[i];
  PalacePetscCall(NEPGetEigenpair(nep, j, &l, nullptr, nullptr, nullptr));
  return l;
}

void SlepcNEPSolverBase::GetEigenvector(int i, ComplexVector &x) const
{
  MFEM_VERIFY(
      v0,
      "Must call SetOperators before using GetEigenvector for SLEPc eigenvalue solver!");
  const int &j = perm.get()[i];
  PalacePetscCall(NEPGetEigenpair(nep, j, nullptr, nullptr, v0, nullptr));
  PalacePetscCall(FromPetscVec(v0, x));
  if (xscale.get()[i] > 0.0)
  {
    x *= xscale.get()[i];
  }
}

BV SlepcNEPSolverBase::GetBV() const
{
  BV bv;
  PalacePetscCall(NEPGetBV(nep, &bv));
  return bv;
}

ST SlepcNEPSolverBase::GetST() const
{
  ST st = nullptr;
  // NEPGetST does not exist.
  return st;
}

RG SlepcNEPSolverBase::GetRG() const
{
  RG rg;
  PalacePetscCall(NEPGetRG(nep, &rg));
  return rg;
}

SlepcNEPSolver::SlepcNEPSolver(MPI_Comm comm, int print, const std::string &prefix)
  : SlepcNEPSolverBase(comm, print, prefix)
{
  opK = opC = opM = nullptr;
  normK = normC = normM = 0.0;
}

void SlepcNEPSolver::SetExtraSystemMatrix(
    std::function<std::unique_ptr<ComplexOperator>(std::complex<double>)> A2)
{
  funcA2 = A2;
}

void SlepcNEPSolver::SetPreconditionerUpdate(
    std::function<
        std::unique_ptr<ComplexOperator>(std::complex<double>, std::complex<double>,
                                         std::complex<double>, std::complex<double>)>
        P)
{
  funcP = P;
}

void SlepcNEPSolver::SetOperators(const ComplexOperator &K, const ComplexOperator &M,
                                  EigenvalueSolver::ScaleType type)
{
  SetOperatorsImpl(K, nullptr, M, type);
}

void SlepcNEPSolver::SetOperators(const ComplexOperator &K, const ComplexOperator &C,
                                  const ComplexOperator &M,
                                  EigenvalueSolver::ScaleType type)
{
  SetOperatorsImpl(K, &C, M, type);
}

void SlepcNEPSolver::SetOperatorsImpl(const ComplexOperator &K, const ComplexOperator *C,
                                      const ComplexOperator &M,
                                      EigenvalueSolver::ScaleType type)
{
  // Construct shell matrices for the scaled operators which define the nonlinear
  // eigenvalue problem. Without C, opC is reset so that the function, Jacobian, and
  // residual do not use a damping matrix from an earlier call.
  const bool first = (opK == nullptr);
  opK = &K;
  opC = C;
  opM = &M;

  if (first)
  {
    const PetscInt n = opK->Height();
    PalacePetscCall(
        MatCreateShell(GetComm(), n, n, PETSC_DECIDE, PETSC_DECIDE, (void *)this, &A));
    PalacePetscCall(
        MatCreateShell(GetComm(), n, n, PETSC_DECIDE, PETSC_DECIDE, (void *)this, &J));
    PalacePetscCall(MatShellSetOperation(A, MATOP_MULT, (void (*)(void))__mat_apply_NEP_A));
    PalacePetscCall(MatShellSetOperation(J, MATOP_MULT, (void (*)(void))__mat_apply_NEP_J));
    PalacePetscCall(MatShellSetVecType(A, PetscVecType()));
    PalacePetscCall(MatShellSetVecType(J, PetscVecType()));
    PalacePetscCall(NEPSetFunction(nep, A, A, __form_NEP_function, NULL));
    PalacePetscCall(NEPSetJacobian(nep, J, __form_NEP_jacobian, NULL));
  }

  if (first && type != ScaleType::NONE)
  {
    normK = linalg::SpectralNorm(GetComm(), *opK, opK->IsReal());
    normC = opC ? linalg::SpectralNorm(GetComm(), *opC, opC->IsReal()) : 0.0;
    normM = linalg::SpectralNorm(GetComm(), *opM, opM->IsReal());
    MFEM_VERIFY(normK >= 0.0 && normC >= 0.0 && normM >= 0.0,
                "Invalid matrix norms for NEP scaling!");
    if (normK > 0 && normC >= 0.0 && normM > 0.0)
    {
      gamma = std::sqrt(normK / normM);
      delta = 2.0 / (normK + gamma * normC);
    }
  }

  // Set up workspace.
  if (!v0)
  {
    PalacePetscCall(MatCreateVecs(A, nullptr, &v0));
  }
  x1.SetSize(opK->Height());
  y1.SetSize(opK->Height());

  // Configure linear solver.
  if (first)
  {
    // SLP.
    PC pc;
    KSP ksp;
    EPS eps;
    PalacePetscCall(NEPSLPGetKSP(nep, &ksp));
    PalacePetscCall(KSPSetType(ksp, KSPPREONLY));
    PalacePetscCall(NEPSLPGetEPS(nep, &eps));
    PalacePetscCall(EPSSetType(eps, EPSKRYLOVSCHUR));
    DS ds;
    PalacePetscCall(EPSGetDS(eps, &ds));
    PalacePetscCall(SynchronizeDS(ds));
    PalacePetscCall(KSPGetPC(ksp, &pc));
    PalacePetscCall(PCSetType(pc, PCSHELL));
    PalacePetscCall(PCShellSetContext(pc, (void *)this));
    PalacePetscCall(PCShellSetApply(pc, __pc_apply_NEP));
  }
}

void SlepcNEPSolver::SetBMat(const Operator &B)
{
  SlepcEigenvalueSolver::SetBMat(B);

  const PetscInt n = B.Height();
  PalacePetscCall(
      MatCreateShell(GetComm(), n, n, PETSC_DECIDE, PETSC_DECIDE, (void *)this, &B0));
  PalacePetscCall(MatShellSetOperation(B0, MATOP_MULT, (void (*)(void))__mat_apply_NEP_B));
  PalacePetscCall(MatShellSetVecType(B0, PetscVecType()));

  BV bv = GetBV();
  PalacePetscCall(BVSetMatrix(bv, B0, PETSC_FALSE));
}

PetscReal SlepcNEPSolver::GetResidualNorm(PetscScalar l, const ComplexVector &x,
                                          ComplexVector &r) const
{
  // Compute the i-th eigenpair residual: || P(λ) x ||₂ = || (K + λ C + λ² M) x ||₂ for
  // eigenvalue λ.
  opK->Mult(x, r);
  if (opC)
  {
    opC->AddMult(x, r, l);
  }
  opM->AddMult(x, r, l * l);
  if (funcA2)
  {
    auto A2 = (*funcA2)(l);
    A2->AddMult(x, r, 1.0 + 0.0i);
  }
  return linalg::Norml2(GetComm(), r);
}

PetscReal SlepcNEPSolver::GetBackwardScaling(PetscScalar l) const
{
  // Make sure not to use norms from scaling as this can be confusing if they are different.
  // Note that SLEPc typically uses ||.||∞, not Frobenius.
  if (normK <= 0.0)
  {
    normK = linalg::SpectralNorm(GetComm(), *opK, opK->IsReal());
  }
  if (normC <= 0.0 && opC)
  {
    normC = linalg::SpectralNorm(GetComm(), *opC, opC->IsReal());
  }
  if (normM <= 0.0)
  {
    normM = linalg::SpectralNorm(GetComm(), *opM, opM->IsReal());
  }
  PetscReal t = PetscAbsScalar(l);
  return normK + t * normC + t * t * normM;
}

}  // namespace palace::slepc

PetscErrorCode __mat_apply_EPS_A0(Mat A, Vec x, Vec y)
{
  PetscFunctionBeginUser;
  palace::slepc::SlepcEPSSolver *ctx;
  PetscCall(MatShellGetContext(A, (void **)&ctx));
  MFEM_VERIFY(ctx, "Invalid PETSc shell matrix context for SLEPc!");

  PetscCall(FromPetscVec(x, ctx->x1));
  ctx->opK->Mult(ctx->x1, ctx->y1);
  ctx->y1 *= ctx->delta;
  PetscCall(ToPetscVec(ctx->y1, y));

  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode __mat_apply_EPS_A1(Mat A, Vec x, Vec y)
{
  PetscFunctionBeginUser;
  palace::slepc::SlepcEPSSolver *ctx;
  PetscCall(MatShellGetContext(A, (void **)&ctx));
  MFEM_VERIFY(ctx, "Invalid PETSc shell matrix context for SLEPc!");

  PetscCall(FromPetscVec(x, ctx->x1));
  ctx->opM->Mult(ctx->x1, ctx->y1);
  ctx->y1 *= ctx->delta * ctx->gamma;
  PetscCall(ToPetscVec(ctx->y1, y));

  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode __mat_apply_EPS_B(Mat A, Vec x, Vec y)
{
  PetscFunctionBeginUser;
  palace::slepc::SlepcEPSSolver *ctx;
  PetscCall(MatShellGetContext(A, (void **)&ctx));
  MFEM_VERIFY(ctx, "Invalid PETSc shell matrix context for SLEPc!");

  PetscCall(FromPetscVec(x, ctx->x1));
  ctx->opB->Mult(ctx->x1.Real(), ctx->y1.Real());
  ctx->opB->Mult(ctx->x1.Imag(), ctx->y1.Imag());
  ctx->y1 *= ctx->delta * ctx->gamma;
  PetscCall(ToPetscVec(ctx->y1, y));

  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode __pc_apply_EPS(PC pc, Vec x, Vec y)
{
  // Solve the linear system associated with the generalized eigenvalue problem: y =
  // M⁻¹ x, or shift-and-invert spectral transformation: y = (K - σ M)⁻¹ x . Enforces the
  // divergence-free constraint using the supplied projector.
  PetscFunctionBeginUser;
  palace::slepc::SlepcEPSSolver *ctx;
  PetscCall(PCShellGetContext(pc, (void **)&ctx));
  MFEM_VERIFY(ctx, "Invalid PETSc shell PC context for SLEPc!");

  PetscCall(FromPetscVec(x, ctx->x1));
  ctx->opInv->Mult(ctx->x1, ctx->y1);
  if (!ctx->sinvert)
  {
    ctx->y1 *= 1.0 / (ctx->delta * ctx->gamma);
  }
  else
  {
    ctx->y1 *= 1.0 / ctx->delta;
  }
  if (ctx->opProj)
  {
    // Mpi::Print(" Before projection: {:e}\n", linalg::Norml2(ctx->GetComm(), ctx->y1));
    ctx->opProj->Mult(ctx->y1);
    // Mpi::Print(" After projection: {:e}\n", linalg::Norml2(ctx->GetComm(), ctx->y1));
  }
  PetscCall(ToPetscVec(ctx->y1, y));

  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode __mat_apply_PEPLinear_L0(Mat A, Vec x, Vec y)
{
  // Apply the linearized operator L₀ = [  0  I ]
  //                                    [ -K -C ] ,
  // or with rational terms (auxiliary blocks uⱼ = wⱼ / γ, scaled poles qⱼ = pⱼ / γ):
  //                               L₀ = [  0  I   0     ]
  //                                    [ -K -C  -cⱼ Bⱼ ]
  //                                    [  0  0   qⱼ I  ] .
  PetscFunctionBeginUser;
  palace::slepc::SlepcPEPLinearSolver *ctx;
  PetscCall(MatShellGetContext(A, (void **)&ctx));
  MFEM_VERIFY(ctx, "Invalid PETSc shell matrix context for SLEPc!");
  PetscCall(FromPetscVec(x, ctx->x1, ctx->x2, &ctx->xa));
  ctx->y1 = ctx->x2;
  if (ctx->opC)
  {
    ctx->opC->Mult(ctx->x2, ctx->y2);
  }
  else
  {
    ctx->y2 = 0.0;
  }
  ctx->rational.AddMult(
      ctx->xa, [](std::complex<double> c, std::complex<double>) { return c; }, ctx->y2);
  ctx->y2 *= ctx->gamma;
  ctx->opK->AddMult(ctx->x1, ctx->y2, std::complex<double>(1.0, 0.0));
  ctx->y2 *= -ctx->delta;
  for (std::size_t k = 0; k < ctx->xa.size(); k++)
  {
    ctx->ya[k].AXPBY(ctx->rational.Pole(k) / ctx->gamma, ctx->xa[k], 0.0);
  }
  ctx->rational.Mask(ctx->ya);
  PetscCall(ToPetscVec(ctx->y1, ctx->y2, y, &ctx->ya));

  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode __mat_apply_PEPLinear_L1(Mat A, Vec x, Vec y)
{
  // Apply the linearized operator L₁ = [ I  0 ]
  //                                    [ 0  M ] ,
  // or with rational terms:       L₁ = [ I  0  0 ]
  //                                    [ 0  M  0 ]
  //                                    [ 0 -I  I ] .
  PetscFunctionBeginUser;
  palace::slepc::SlepcPEPLinearSolver *ctx;
  PetscCall(MatShellGetContext(A, (void **)&ctx));
  MFEM_VERIFY(ctx, "Invalid PETSc shell matrix context for SLEPc!");

  PetscCall(FromPetscVec(x, ctx->x1, ctx->x2, &ctx->xa));
  ctx->y1 = ctx->x1;
  ctx->opM->Mult(ctx->x2, ctx->y2);
  ctx->y2 *= ctx->delta * ctx->gamma * ctx->gamma;
  for (std::size_t k = 0; k < ctx->xa.size(); k++)
  {
    ctx->ya[k].AXPBYPCZ(1.0, ctx->xa[k], -1.0, ctx->x2, 0.0);
  }
  ctx->rational.Mask(ctx->ya);
  PetscCall(ToPetscVec(ctx->y1, ctx->y2, y, &ctx->ya));

  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode __mat_apply_PEPLinear_B(Mat A, Vec x, Vec y)
{
  PetscFunctionBeginUser;
  palace::slepc::SlepcPEPLinearSolver *ctx;
  PetscCall(MatShellGetContext(A, (void **)&ctx));
  MFEM_VERIFY(ctx, "Invalid PETSc shell matrix context for SLEPc!");

  PetscCall(FromPetscVec(x, ctx->x1, ctx->x2, &ctx->xa));
  ctx->opB->Mult(ctx->x1.Real(), ctx->y1.Real());
  ctx->opB->Mult(ctx->x1.Imag(), ctx->y1.Imag());
  ctx->opB->Mult(ctx->x2.Real(), ctx->y2.Real());
  ctx->opB->Mult(ctx->x2.Imag(), ctx->y2.Imag());
  ctx->y1 *= ctx->delta * ctx->gamma * ctx->gamma;
  ctx->y2 *= ctx->delta * ctx->gamma * ctx->gamma;
  for (std::size_t k = 0; k < ctx->xa.size(); k++)
  {
    // The auxiliary blocks use the (scaled) Euclidean inner product.
    ctx->ya[k].AXPBY(ctx->delta * ctx->gamma * ctx->gamma, ctx->xa[k], 0.0);
  }
  PetscCall(ToPetscVec(ctx->y1, ctx->y2, y, &ctx->ya));

  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode __pc_apply_PEPLinear(PC pc, Vec x, Vec y)
{
  // Solve the linear system associated with the generalized eigenvalue problem after
  // linearization: y = L₁⁻¹ x, or with the shift-and-invert spectral transformation:
  // y = (L₀ - σ L₁)⁻¹ x, with:
  //               L₀ = [  0  I ]    L₁ = [ I  0 ]
  //                    [ -K -C ] ,       [ 0  M ] .
  // Enforces the divergence-free constraint using the supplied projector.
  // With rational terms, block elimination of the auxiliary rows (right-hand sides bⱼ)
  // leaves one solve with T(σ) = K + σ C + σ² M + Σⱼ cⱼ σ² / (σ - pⱼ) Bⱼ, the operator of
  // the linear solver, for the second block y₂:
  //   T(σ) y₂ = K x₁ - σ / (δ γ) x₂ + Σⱼ cⱼ σ γ / (σ - pⱼ) Bⱼ bⱼ ,
  //   y₁ = γ / σ (y₂ - x₁) ,   uⱼ = (σ y₂ - γ bⱼ) / (σ - pⱼ) .
  PetscFunctionBeginUser;
  palace::slepc::SlepcPEPLinearSolver *ctx;
  PetscCall(PCShellGetContext(pc, (void **)&ctx));
  MFEM_VERIFY(ctx, "Invalid PETSc shell PC context for SLEPc!");

  PetscCall(FromPetscVec(x, ctx->x1, ctx->x2, &ctx->xa));
  if (!ctx->sinvert)
  {
    MFEM_VERIFY(ctx->xa.empty(),
                "SlepcPEPLinearSolver with rational terms requires shift-and-invert!");
    ctx->y1 = ctx->x1;
    if (ctx->opProj)
    {
      // Mpi::Print(" Before projection: {:e}\n", linalg::Norml2(ctx->GetComm(), ctx->y1));
      ctx->opProj->Mult(ctx->y1);
      // Mpi::Print(" Before projection: {:e}\n", linalg::Norml2(ctx->GetComm(), ctx->y1));
    }

    ctx->opInv->Mult(ctx->x2, ctx->y2);
    ctx->y2 *= 1.0 / (ctx->delta * ctx->gamma * ctx->gamma);
    if (ctx->opProj)
    {
      // Mpi::Print(" Before projection: {:e}\n", linalg::Norml2(ctx->GetComm(), ctx->y2));
      ctx->opProj->Mult(ctx->y2);
      // Mpi::Print(" Before projection: {:e}\n", linalg::Norml2(ctx->GetComm(), ctx->y2));
    }
  }
  else
  {
    ctx->y1.AXPBY(-ctx->sigma / (ctx->delta * ctx->gamma), ctx->x2, 0.0);  // Temporarily
    ctx->opK->AddMult(ctx->x1, ctx->y1, std::complex<double>(1.0, 0.0));
    ctx->rational.AddMult(
        ctx->xa, [ctx](std::complex<double> c, std::complex<double> p)
        { return c * ctx->sigma * ctx->gamma / (ctx->sigma - p); }, ctx->y1);
    ctx->opInv->Mult(ctx->y1, ctx->y2);
    if (ctx->opProj)
    {
      // Mpi::Print(" Before projection: {:e}\n", linalg::Norml2(ctx->GetComm(), ctx->y2));
      ctx->opProj->Mult(ctx->y2);
      // Mpi::Print(" Before projection: {:e}\n", linalg::Norml2(ctx->GetComm(), ctx->y2));
    }
    for (std::size_t k = 0; k < ctx->xa.size(); k++)
    {
      const std::complex<double> d = ctx->sigma - ctx->rational.Pole(k);
      ctx->ya[k].AXPBYPCZ(ctx->sigma / d, ctx->y2, -ctx->gamma / d, ctx->xa[k], 0.0);
    }
    ctx->rational.Mask(ctx->ya);

    ctx->y1.AXPBYPCZ(ctx->gamma / ctx->sigma, ctx->y2, -ctx->gamma / ctx->sigma, ctx->x1,
                     0.0);
    if (ctx->opProj)
    {
      // Without this projection, gradients are eigenvectors with λ = 0, which dominate the
      // targeted eigenvalues when these are farther from σ than σ from 0. The divergence of
      // y1 is already at round-off for a projected basis, so a loose relative tolerance
      // suffices to keep it from growing.
      ctx->opProj->Mult(ctx->y1, 1.0e-3);
    }
  }
  PetscCall(ToPetscVec(ctx->y1, ctx->y2, y, &ctx->ya));

  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode __mat_apply_PEP_A0(Mat A, Vec x, Vec y)
{
  // Apply the scaled operator A₀ = δ K, for the scaled polynomial δ P(γ μ) = A₀ + μ A₁ +
  // μ² A₂ with λ = γ μ.
  PetscFunctionBeginUser;
  palace::slepc::SlepcPEPSolver *ctx;
  PetscCall(MatShellGetContext(A, (void **)&ctx));
  MFEM_VERIFY(ctx, "Invalid PETSc shell matrix context for SLEPc!");

  PetscCall(FromPetscVec(x, ctx->x1));
  ctx->opK->Mult(ctx->x1, ctx->y1);
  ctx->y1 *= ctx->delta;
  PetscCall(ToPetscVec(ctx->y1, y));

  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode __mat_apply_PEP_A1(Mat A, Vec x, Vec y)
{
  // Apply the scaled operator A₁ = δ γ C.
  PetscFunctionBeginUser;
  palace::slepc::SlepcPEPSolver *ctx;
  PetscCall(MatShellGetContext(A, (void **)&ctx));
  MFEM_VERIFY(ctx, "Invalid PETSc shell matrix context for SLEPc!");

  PetscCall(FromPetscVec(x, ctx->x1));
  if (ctx->opC)
  {
    ctx->opC->Mult(ctx->x1, ctx->y1);
    ctx->y1 *= ctx->delta * ctx->gamma;
  }
  else
  {
    ctx->y1 = 0.0;
  }
  PetscCall(ToPetscVec(ctx->y1, y));

  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode __mat_apply_PEP_A2(Mat A, Vec x, Vec y)
{
  // Apply the scaled operator A₂ = δ γ² M.
  PetscFunctionBeginUser;
  palace::slepc::SlepcPEPSolver *ctx;
  PetscCall(MatShellGetContext(A, (void **)&ctx));
  MFEM_VERIFY(ctx, "Invalid PETSc shell matrix context for SLEPc!");

  PetscCall(FromPetscVec(x, ctx->x1));
  ctx->opM->Mult(ctx->x1, ctx->y1);
  ctx->y1 *= ctx->delta * ctx->gamma * ctx->gamma;
  PetscCall(ToPetscVec(ctx->y1, y));

  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode __mat_apply_PEP_B(Mat A, Vec x, Vec y)
{
  PetscFunctionBeginUser;
  palace::slepc::SlepcPEPSolver *ctx;
  PetscCall(MatShellGetContext(A, (void **)&ctx));
  MFEM_VERIFY(ctx, "Invalid PETSc shell matrix context for SLEPc!");

  PetscCall(FromPetscVec(x, ctx->x1));
  ctx->opB->Mult(ctx->x1.Real(), ctx->y1.Real());
  ctx->opB->Mult(ctx->x1.Imag(), ctx->y1.Imag());
  ctx->y1 *= ctx->delta * ctx->gamma;
  PetscCall(ToPetscVec(ctx->y1, y));

  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode __pc_apply_PEP(PC pc, Vec x, Vec y)
{
  // Solve the linear system associated with the generalized eigenvalue problem: y = M⁻¹ x,
  // or shift-and-invert spectral transformation: y = P(σ)⁻¹ x . Enforces the divergence-
  // free constraint using the supplied projector.
  PetscFunctionBeginUser;
  palace::slepc::SlepcPEPSolver *ctx;
  PetscCall(PCShellGetContext(pc, (void **)&ctx));
  MFEM_VERIFY(ctx, "Invalid PETSc shell PC context for SLEPc!");

  PetscCall(FromPetscVec(x, ctx->x1));
  ctx->opInv->Mult(ctx->x1, ctx->y1);
  if (!ctx->sinvert)
  {
    ctx->y1 *= 1.0 / (ctx->delta * ctx->gamma * ctx->gamma);
  }
  else
  {
    ctx->y1 *= 1.0 / ctx->delta;
  }
  if (ctx->opProj)
  {
    // Mpi::Print(" Before projection: {:e}\n", linalg::Norml2(ctx->GetComm(), ctx->y1));
    ctx->opProj->Mult(ctx->y1);
    // Mpi::Print(" After projection: {:e}\n", linalg::Norml2(ctx->GetComm(), ctx->y1));
  }
  PetscCall(ToPetscVec(ctx->y1, y));

  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode __mat_apply_NEP_A(Mat A, Vec x, Vec y)
{
  PetscFunctionBeginUser;
  palace::slepc::SlepcNEPSolver *ctx;
  PetscCall(MatShellGetContext(A, (void **)&ctx));
  MFEM_VERIFY(ctx, "Invalid PETSc shell matrix context for SLEPc!");
  PetscCall(FromPetscVec(x, ctx->x1));
  ctx->opA->Mult(ctx->x1, ctx->y1);
  PetscCall(ToPetscVec(ctx->y1, y));
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode __mat_apply_NEP_J(Mat J, Vec x, Vec y)
{
  PetscFunctionBeginUser;
  palace::slepc::SlepcNEPSolver *ctx;
  PetscCall(MatShellGetContext(J, (void **)&ctx));
  MFEM_VERIFY(ctx, "Invalid PETSc shell matrix context for SLEPc!");
  PetscCall(FromPetscVec(x, ctx->x1));
  ctx->opJ->Mult(ctx->x1, ctx->y1);
  if (ctx->opA_jac)
  {
    ctx->opA_jac->AddMult(ctx->x1, ctx->y1, ctx->logd_J);
  }
  PetscCall(ToPetscVec(ctx->y1, y));
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode __mat_apply_NEP_B(Mat A, Vec x, Vec y)
{
  PetscFunctionBeginUser;
  palace::slepc::SlepcNEPSolver *ctx;
  PetscCall(MatShellGetContext(A, (void **)&ctx));
  MFEM_VERIFY(ctx, "Invalid PETSc shell matrix context for SLEPc!");
  PetscCall(FromPetscVec(x, ctx->x1));
  ctx->opB->Mult(ctx->x1.Real(), ctx->y1.Real());
  ctx->opB->Mult(ctx->x1.Imag(), ctx->y1.Imag());
  PetscCall(ToPetscVec(ctx->y1, y));
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode __pc_apply_NEP(PC pc, Vec x, Vec y)
{
  PetscFunctionBeginUser;
  palace::slepc::SlepcNEPSolver *ctx;
  PetscCall(PCShellGetContext(pc, (void **)&ctx));
  MFEM_VERIFY(ctx, "Invalid PETSc shell PC context for SLEPc!");
  PetscCall(FromPetscVec(x, ctx->x1));
  // Updating PC for new λ is needed for SLP, but should not be done for NLEIGS.
  if (ctx->new_lambda && !ctx->first_pc)
  {
    if (ctx->lambda.imag() == 0.0)
      ctx->lambda = ctx->sigma;
    ctx->opA2_pc = (*ctx->funcA2)(ctx->lambda);
    ctx->opA_pc =
        palace::BuildOperatorWithA2({1.0 + 0.0i, ctx->lambda, ctx->lambda * ctx->lambda},
                                    {ctx->opK, ctx->opC, ctx->opM}, ctx->opA2_pc.get());
    ctx->opP_pc = (*ctx->funcP)(std::complex<double>(1.0, 0.0), ctx->lambda,
                                ctx->lambda * ctx->lambda,
                                ctx->lambda / std::complex<double>(0.0, 1.0));
    ctx->opInv->SetOperators(*ctx->opA_pc, *ctx->opP_pc);
    ctx->new_lambda = false;
  }
  else if (ctx->first_pc)
  {
    ctx->first_pc = false;
    ctx->new_lambda = false;
  }
  ctx->opInv->Mult(ctx->x1, ctx->y1);
  if (ctx->opProj)
  {
    // Mpi::Print(" Before projection: {:e}\n", linalg::Norml2(ctx->GetComm(), ctx->y1));
    ctx->opProj->Mult(ctx->y1);
    // Mpi::Print(" After projection: {:e}\n", linalg::Norml2(ctx->GetComm(), ctx->y1));
  }
  PetscCall(ToPetscVec(ctx->y1, y));
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode __form_NEP_function(NEP nep, PetscScalar lambda, Mat fun, Mat B, void *ctx)
{
  PetscFunctionBeginUser;
  palace::slepc::SlepcNEPSolver *ctxF;
  PetscCall(MatShellGetContext(fun, (void **)&ctxF));
  // A(λ) = K + λ C + λ² M + A2(λ).
  ctxF->opA2 = (*ctxF->funcA2)(lambda);
  ctxF->opA =
      palace::BuildOperatorWithA2({1.0 + 0.0i, lambda, lambda * lambda},
                                  {ctxF->opK, ctxF->opC, ctxF->opM}, ctxF->opA2.get());
  ctxF->lambda = lambda;
  ctxF->new_lambda = true;  // flag to update the preconditioner in SLP
  PetscFunctionReturn(PETSC_SUCCESS);
}

PetscErrorCode __form_NEP_jacobian(NEP nep, PetscScalar lambda, Mat fun, void *ctx)
{
  PetscFunctionBeginUser;
  palace::slepc::SlepcNEPSolver *ctxF;
  PetscCall(MatShellGetContext(fun, (void **)&ctxF));
  // A(λ) = K + λ C + λ² M + A2(λ).
  // J(λ) = C + 2 λ M + A2'(λ).
  // The A2 finite difference is a matrix-free sum (each A2 may itself be a matrix-free
  // SumComplexOperator carrying the wave-port correction).
  ctxF->opA2_jac = (*ctxF->funcA2)(lambda);
  const auto eps = std::sqrt(std::numeric_limits<double>::epsilon());
  ctxF->opA2p = (*ctxF->funcA2)(lambda * (1.0 + eps));
  std::complex<double> denom = eps * lambda;
  auto opAJ = std::make_unique<palace::SumComplexOperator>(ctxF->opA2p->Height(),
                                                           ctxF->opA2p->Width());
  opAJ->AddOperator(*ctxF->opA2p, 1.0 / denom);
  opAJ->AddOperator(*ctxF->opA2_jac, -1.0 / denom);
  ctxF->opAJ = std::move(opAJ);
  ctxF->opJ =
      palace::BuildOperatorWithA2({0.0 + 0.0i, 1.0 + 0.0i, 2.0 * lambda},
                                  {ctxF->opK, ctxF->opC, ctxF->opM}, ctxF->opAJ.get());
  if (!ctxF->poles.Empty())
  {
    ctxF->opA_jac = palace::BuildOperatorWithA2({1.0 + 0.0i, lambda, lambda * lambda},
                                                {ctxF->opK, ctxF->opC, ctxF->opM},
                                                ctxF->opA2_jac.get());
    ctxF->logd_J = ctxF->poles.LogDerivative(lambda);
  }
  PetscFunctionReturn(PETSC_SUCCESS);
}

#endif
