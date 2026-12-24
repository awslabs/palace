// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "arpack.hpp"

#if defined(PALACE_WITH_ARPACK)

#include <algorithm>
#include <string>
#include <mfem.hpp>
// clang-format off
#include <parpack.hpp>  // ARPACK headers
#include <debug_c.hpp>
#include <stat_c.hpp>
// clang-format on
#include "linalg/divfree.hpp"
#include "utils/communication.hpp"

using namespace std::complex_literals;

namespace
{

void CheckInfoAUPD(a_int info)
{
  // info = 1 is not an error: the maximum number of iterations was taken, and iparam(5)
  // of the requested eigenvalues have converged. They are extracted and their number
  // returned, as SLEPc does; the caller decides whether it has the modes it needs.
  if (info != 0 && info != 1)
  {
    std::string msg = "ARPACK pznaupd error: ";
    switch (info)
    {
      case 2:
        msg += "No longer an informational error (deprecated starting with "
               "release 2 of ARPACK)!";
        break;
      case 3:
        msg += "No shifts could be applied during a cycle of the Implicitly "
               "restarted Arnoldi iteration!";
        break;
      case -1:
        msg += "N must be positive!";
        break;
      case -2:
        msg += "NEV must be positive!";
        break;
      case -3:
        msg += "NCV <= NEV + 1 or NCV > N!";
        break;
      case -4:
        msg += "The maximum number of Arnoldi update iterations allowed must "
               "be greater than zero!";
        break;
      case -5:
        msg += "WHICH must be one of 'LM', 'SM', 'LR', 'SR', 'LI', 'SI'";
        break;
      case -6:
        msg += "BMAT must be one of 'I' or 'G'!";
        break;
      case -7:
        msg += "Length of private work array WORKL is not sufficient!";
        break;
      case -8:
        msg += "Error return from LAPACK eigenvalue calculation!";
        break;
      case -9:
        msg += "Starting vector is zero!";
        break;
      case -10:
        msg += "IPARAM(7) must be 1, 2, or 3!";
        break;
      case -11:
        msg += "IPARAM(7) = 1 and BMAT = 'G' are incompatible!";
        break;
      case -12:
        msg += "IPARAM(1) must be equal to 0 or 1!";
        break;
      case -9999:
        msg += "Could not build an Arnoldi factorization!";
        break;
      default:
        msg += "Unknown ARPACK error message!";
        break;
    }
    MFEM_ABORT(msg.c_str());
  }
}

void CheckInfoEUPD(a_int info)
{
  if (info != 0)
  {
    std::string msg = "ARPACK pzneupd error: ";
    switch (info)
    {
      case 1:
        msg += "The Schur form computed by LAPACK routine csheqr could not "
               "be reordered by LAPACK routine ztrsen!";
        break;
      case -1:
        msg += "N must be positive!";
        break;
      case -2:
        msg += "NEV must be positive!";
        break;
      case -3:
        msg += "NCV <= NEV + 1 or NCV > N!";
        break;
      case -4:
        msg += "The maximum number of Arnoldi update iterations allowed must "
               "be greater than zero!";
        break;
      case -5:
        msg += "WHICH must be one of 'LM', 'SM', 'LR', 'SR', 'LI', 'SI'";
        break;
      case -6:
        msg += "BMAT must be one of 'I' or 'G'!";
        break;
      case -7:
        msg += "Length of private work array WORKL is not sufficient!";
        break;
      case -8:
        msg += "Error return from LAPACK eigenvalue calculation!";
        break;
      case -9:
        msg += "Error return from calculation of eigenvectors!";
        break;
      case -10:
        msg += "IPARAM(7) must be 1, 2, or 3!";
        break;
      case -11:
        msg += "IPARAM(7) = 1 and BMAT = 'G' are incompatible!";
        break;
      case -12:
        msg += "HOWMNY = 'S' not yet implemented!";
        break;
      case -13:
        msg += "HOWMNY must be one of 'A' or 'P' if RVEC = true!";
        break;
      case -14:
        msg += "PZNAUPD did not find any eigenvalues to sufficient accuracy!";
        break;
      case -15:
        msg += "ZNEUPD got a different count of the number of converged Ritz "
               "values than ZNAUPD got!";
        break;
      default:
        msg += "Unknown ARPACK error message!";
        break;
    }
    MFEM_ABORT(msg.c_str());
  }
}

}  // namespace

namespace palace::arpack
{

// Base class methods.

ArpackEigenvalueSolver::ArpackEigenvalueSolver(MPI_Comm comm, int print)
  : comm(comm), print(print)
{
  // Initialization.
  info = 0;
  nev = ncv = 0;
  n = -1;  // Set by SetOperators, zero on a process without unknowns
  rtol = 0.0;
  arpack_it = 0;
  which_type = WhichType::LARGEST_MAGNITUDE;
  gamma = delta = 1.0;
  sinvert = false;
  sigma = 0.0;

  opInv = nullptr;
  opProj = nullptr;
  opB = nullptr;

  // Configure debugging output.
  a_int logfill = 6, ndigit = -6, mgetv0 = 0;
  a_int _aupd = (print > 2) ? 1 : 0, _aup2 = (print > 2) ? 2 : ((print > 0) ? 1 : 0),
        _aitr = 0, _eigh = 0, _gets = 0, _apps = 0, _eupd = 0;
  debug_c(logfill, ndigit, mgetv0, _aupd, _aup2, _aitr, _eigh, _gets, _apps, _eupd, _aupd,
          _aup2, _aitr, _eigh, _gets, _apps, _eupd, _aupd, _aup2, _aitr, _eigh, _gets,
          _apps, _eupd);
  cstatn_c();
}

void ArpackEigenvalueSolver::SetLinearSolver(ComplexKspSolver &ksp)
{
  opInv = &ksp;
}

void ArpackEigenvalueSolver::SetDivFreeProjector(
    const DivFreeSolver<ComplexVector> &divfree)
{
  opProj = &divfree;
}

void ArpackEigenvalueSolver::SetBMat(const Operator &B)
{
  MFEM_VERIFY(!opB || opB->Height() == B.Height(),
              "Invalid modification of eigenvalue problem size!");
  opB = &B;
}

void ArpackEigenvalueSolver::SetNumModes(int num_eig, int num_vec)
{
  if (nev > 0 && num_eig != nev)
  {
    eig.reset();
    perm.reset();
    res.reset();
    xscale.reset();
  }
  if (ncv > 0 && num_vec != ncv)
  {
    V.reset();
  }
  nev = num_eig;
  ncv = num_vec;
}

void ArpackEigenvalueSolver::SetTol(double tol)
{
  rtol = tol;
}

void ArpackEigenvalueSolver::SetMaxIter(int max_it)
{
  arpack_it = max_it;
}

void ArpackEigenvalueSolver::SetWhichEigenpairs(EigenvalueSolver::WhichType type)
{
  which_type = type;
}

void ArpackEigenvalueSolver::SetShiftInvert(std::complex<double> s, bool precond)
{
  MFEM_VERIFY(!precond, "ARPACK eigenvalue solver does not support preconditioned "
                        "spectral transformation option!");
  sigma = s;
  sinvert = true;
}

void ArpackEigenvalueSolver::SetInitialSpace(const ComplexVector &v)
{
  MFEM_VERIFY(
      n >= 0,
      "Must call SetOperators before using SetInitialSpace for ARPACK eigenvalue solver!");
  if (!r)
  {
    r = std::make_unique<std::complex<double>[]>(n);
  }
  MFEM_VERIFY(v.Size() == n, "Invalid size mismatch for provided initial space vector!");
  v.Get(r.get(), n, false);
  info = 1;
}

int ArpackEigenvalueSolver::SolveInternal(int n, std::complex<double> *r,
                                          std::complex<double> *V,
                                          std::complex<double> *eig, int *perm)
{
  a_int iparam[11] = {0};
  iparam[0] = 1;                 // Exact shifts
  iparam[2] = (a_int)arpack_it;  // Maximum number of Arnoldi iterations
  iparam[3] = 1;                 // Block size
  iparam[4] = 0;                 // Number of converged Ritz values
  iparam[6] = sinvert ? 3 : 1;   // Problem mode

  ::arpack::bmat bmat_option =
      (opB) ? ::arpack::bmat::generalized : ::arpack::bmat::identity;

  ::arpack::which which_option = ::arpack::which::largest_magnitude;
  switch (which_type)
  {
    case WhichType::LARGEST_MAGNITUDE:
    case WhichType::TARGET_MAGNITUDE:
      which_option = ::arpack::which::largest_magnitude;
      break;
    case WhichType::SMALLEST_MAGNITUDE:
      which_option = ::arpack::which::smallest_magnitude;
      break;
    case WhichType::LARGEST_REAL:
      which_option = ::arpack::which::largest_real;
      break;
    case WhichType::SMALLEST_REAL:
      which_option = ::arpack::which::smallest_real;
      break;
    case WhichType::LARGEST_IMAGINARY:
      which_option = ::arpack::which::largest_imaginary;
      break;
    case WhichType::SMALLEST_IMAGINARY:
      which_option = ::arpack::which::smallest_imaginary;
      break;
    case WhichType::TARGET_IMAGINARY:
      MFEM_VERIFY(sinvert, "ARPACK TARGET_IMAGINARY requires a shift-and-invert "
                           "spectral transformation!");
      // ARPACK selects Ritz values of the shift-inverted spectrum θ ≈ 1/(λ - σ), σ =
      // i·target. Im(θ) has opposite sign from Im(λ) - Im(σ). Use the imaginary selector
      // that stays on the target side, then sort the extracted original eigenvalues by
      // imaginary distance to σ.
      which_option = ::arpack::which::smallest_imaginary;
      break;
    case WhichType::TARGET_REAL:
      MFEM_ABORT("ARPACK eigenvalue solver does not implement TARGET_REAL for "
                 "SetWhichEigenpairs!");
      break;
  }

  // PARPACK requires unknowns on every process of its communicator. A process without
  // unknowns is left out of it: it applies the operators, which are collective on all
  // processes, when PARPACK asks the others to, and receives the results from root.
  const bool has_unknowns = (n > 0);
  int num_empty = !has_unknowns, root = 0;
  Mpi::GlobalSum(1, &num_empty, comm);
  MPI_Comm arpack_comm = comm;
  if (num_empty > 0)
  {
    MFEM_VERIFY(num_empty < Mpi::Size(comm),
                "ARPACK eigenvalue solver called for a problem without unknowns!");
    MPI_Comm_split(comm, has_unknowns ? 0 : MPI_UNDEFINED, Mpi::Rank(comm), &arpack_comm);
    root = has_unknowns ? Mpi::Rank(comm) : Mpi::Size(comm);
    Mpi::GlobalMin(1, &root, comm);
  }
  MPI_Fint fcomm = MPI_Comm_c2f(arpack_comm);
  auto Share = [&](int len, auto *buff)
  {
    if (num_empty > 0)
    {
      Mpi::Broadcast(len, buff, root, comm);
    }
  };

  // Allocate work arrays.
  a_int lworkl = 3 * ncv * ncv + 5 * ncv;
  auto workd = std::make_unique<std::complex<double>[]>(3 * n);
  auto workl = std::make_unique<std::complex<double>[]>(lworkl);
  auto rwork = std::make_unique<double[]>(ncv);

  // Begin RCI loop. Without unknowns, ipntr stays at the start of the empty workd.
  a_int ido = 0, ainfo = (a_int)info, ipntr[14] = {1, 1, 1};
  while (true)
  {
    // Call complex problem driver.
    if (has_unknowns)
    {
      naupd(fcomm, ido, bmat_option, (a_int)n, which_option, (a_int)nev, rtol, r,
            (a_int)ncv, V, (a_int)n, iparam, ipntr, workd.get(), workl.get(), lworkl,
            rwork.get(), ainfo);
    }
    Share(1, &ainfo);
    CheckInfoAUPD(ainfo);
    Share(1, &ido);

    // We never use pre-computed B * x in workd[ipntr[2] - 1].
    if (ido == 1 || ido == -1)
    {
      ApplyOp(&workd.get()[ipntr[0] - 1], &workd.get()[ipntr[1] - 1]);
    }
    else if (ido == 2)
    {
      ApplyOpB(&workd.get()[ipntr[0] - 1], &workd.get()[ipntr[1] - 1]);
    }
    else if (ido == 99)
    {
      break;
    }
    else
    {
      MFEM_ABORT("Internal error in ARPACK RCI interface!");
    }
  }

  // Print some log information.
  Share(11, iparam);
  int num_it = static_cast<int>(iparam[2]);
  int num_conv = static_cast<int>(iparam[4]);
  if (print > 0)
  {
    Mpi::Print(comm,
               "\n ARPACK {} eigensolve {} ({:d} eigenpairs); iterations {:d}\n"
               " Total number of linear systems solved: {:d}\n"
               " Total number of linear solver iterations: {:d}\n",
               GetName(), (num_conv >= nev) ? "converged" : "finished", num_conv, num_it,
               opInv->NumTotalMult(), opInv->NumTotalMultIterations());
  }
  if (num_conv < nev)
  {
    Mpi::Warning(
        comm, "ARPACK eigenvalue solver found only {:d} of requested {:d} eigenvalues!\n",
        num_conv, nev);
  }

  // Postprocess eigenvalues and eigenvectors. Without a converged eigenvalue, pzneupd
  // extracts no eigenpair (info = -14).
  if (num_conv > 0 && has_unknowns)
  {
    a_int rvec = 1;
    ::arpack::howmny howmny_option = ::arpack::howmny::ritz_vectors;

    // Allocate eigenvalue storage and work arrays.
    auto select = std::make_unique<a_int[]>(ncv);
    auto workev = std::make_unique<std::complex<double>[]>(2 * ncv);

    // Call complex problem driver.
    neupd(fcomm, rvec, howmny_option, select.get(), eig, V, (a_int)n, sigma / gamma,
          workev.get(), bmat_option, (a_int)n, which_option, (a_int)nev, rtol, r,
          (a_int)ncv, V, (a_int)n, iparam, ipntr, workd.get(), workl.get(), lworkl,
          rwork.get(), ainfo);
  }
  if (num_empty > 0 && has_unknowns)
  {
    MPI_Comm_free(&arpack_comm);
  }
  if (num_conv == 0)
  {
    return 0;
  }
  Share(1, &ainfo);
  CheckInfoEUPD(ainfo);
  Share(nev, eig);

  // Unscale and properly sort the eigenvalues.
  auto CompareReal = [&eig](const int &l, const int &r)
  { return eig[l].real() < eig[r].real(); };
  auto CompareImag = [&eig](const int &l, const int &r)
  { return eig[l].imag() < eig[r].imag(); };
  auto CompareAbs = [&eig](const int &l, const int &r)
  { return std::abs(eig[l]) < std::abs(eig[r]); };
  const auto OnTargetImagSide = [this](const std::complex<double> &lambda)
  {
    if (sigma.imag() > 0.0)
    {
      return lambda.imag() >= sigma.imag();
    }
    if (sigma.imag() < 0.0)
    {
      return lambda.imag() <= sigma.imag();
    }
    return true;
  };
  auto CompareTargetImag = [this, &eig, &OnTargetImagSide](const int &l, const int &r)
  {
    const bool l_on_target_side = OnTargetImagSide(eig[l]);
    const bool r_on_target_side = OnTargetImagSide(eig[r]);
    if (l_on_target_side != r_on_target_side)
    {
      return l_on_target_side;
    }
    // d* = distance to the target, per component (imaginary part first: TARGET_IMAGINARY
    // ranks by closeness in Im(λ), with Re(λ) and |λ - σ| as tie-breakers).
    const double target = sigma.imag();
    const double l_dist_imag = std::abs(eig[l].imag() - target);
    const double r_dist_imag = std::abs(eig[r].imag() - target);
    if (l_dist_imag != r_dist_imag)
    {
      return l_dist_imag < r_dist_imag;
    }
    const double l_dist_real = std::abs(eig[l].real() - sigma.real());
    const double r_dist_real = std::abs(eig[r].real() - sigma.real());
    if (l_dist_real != r_dist_real)
    {
      return l_dist_real < r_dist_real;
    }
    return std::abs(eig[l] - sigma) < std::abs(eig[r] - sigma);
  };
  for (int i = 0; i < nev; i++)
  {
    eig[i] = eig[i] * gamma;
    perm[i] = i;
  }
  // Only the first num_conv eigenvalues are set when fewer than nev converged.
  const int num_extracted = std::min(num_conv, nev);
  if (which_type == WhichType::TARGET_IMAGINARY)
  {
    std::sort(perm, perm + num_extracted, CompareTargetImag);
    int num_target_side = 0;
    for (int i = 0; i < num_extracted; i++)
    {
      // In-place compaction: num_target_side <= i always, so perm[i] is read before it
      // can be overwritten (at worst a safe self-assignment).
      if (OnTargetImagSide(eig[perm[i]]))
      {
        perm[num_target_side++] = perm[i];
      }
    }
    if (num_target_side < num_conv)
    {
      Mpi::Warning(comm,
                   "ARPACK TARGET_IMAGINARY discarded {:d} extracted eigenvalue{} on "
                   "the wrong side of the target!\n",
                   num_extracted - num_target_side,
                   (num_extracted - num_target_side > 1) ? "s" : "");
    }
    num_conv = num_target_side;
  }
  else if (which_option == ::arpack::which::largest_real ||
           which_option == ::arpack::which::smallest_real)
  {
    std::sort(perm, perm + num_extracted, CompareReal);
  }
  else if (which_option == ::arpack::which::largest_imaginary ||
           which_option == ::arpack::which::smallest_imaginary)
  {
    std::sort(perm, perm + num_extracted, CompareImag);
  }
  else
  {
    std::sort(perm, perm + num_extracted, CompareAbs);
  }

  return num_conv;
}

void ArpackEigenvalueSolver::CheckParameters() const
{
  MFEM_VERIFY(n >= 0, "Operators are not set for ARPACK eigenvalue solver!");
  MFEM_VERIFY(nev > 0, "Number of requested modes is not positive!");
  MFEM_VERIFY(rtol > 0.0, "Eigensolver tolerance is not positive!");
  MFEM_VERIFY(opInv, "No linear solver provided for operator!");
}

std::complex<double> ArpackEigenvalueSolver::GetEigenvalue(int i) const
{
  MFEM_VERIFY(eig && i >= 0 && i < nev,
              "Out of range eigenpair requested (i = " << i << ", nev = " << nev << ")!");
  const int &j = perm.get()[i];
  return eig.get()[j];
}

void ArpackEigenvalueSolver::GetEigenvector(int i, ComplexVector &x) const
{
  MFEM_VERIFY(eig && i >= 0 && i < nev,
              "Out of range eigenpair requested (i = " << i << ", nev = " << nev << ")!");
  MFEM_VERIFY(x.Size() == n, "Invalid size mismatch for provided eigenvector!");
  const int &j = perm.get()[i];
  x.Set(V.get() + j * n, n, false);
  if (xscale.get()[j] > 0.0)
  {
    x *= xscale.get()[j];
  }
}

double ArpackEigenvalueSolver::GetEigenvectorNorm(const ComplexVector &x,
                                                  ComplexVector &Bx) const
{
  if (opB)
  {
    return linalg::Norml2(comm, x, *opB, Bx);
  }
  else
  {
    return linalg::Norml2(comm, x);
  }
}

double ArpackEigenvalueSolver::GetError(int i, EigenvalueSolver::ErrorType type) const
{
  MFEM_VERIFY(eig && i >= 0 && i < nev,
              "Out of range eigenpair requested (i = " << i << ", nev = " << nev << ")!");
  const int &j = perm.get()[i];
  switch (type)
  {
    case ErrorType::ABSOLUTE:
      return res.get()[j];
    case ErrorType::RELATIVE:
      return res.get()[j] / std::abs(eig.get()[j]);
    case ErrorType::BACKWARD:
      return res.get()[j] / GetBackwardScaling(eig.get()[j]);
  }
  return 0.0;
}

void ArpackEigenvalueSolver::RescaleEigenvectors(int num_eig)
{
  // The eigenpair i is at the index perm[i] of eig and V, which after the target-side
  // compaction of SolveInternal can be num_eig or more: res and xscale are indexed as eig,
  // for the eigenpairs i < num_eig.
  res = std::make_unique<double[]>(nev);
  xscale = std::make_unique<double[]>(nev);
  for (int i = 0; i < std::min(num_eig, nev); i++)
  {
    const int j = perm.get()[i];
    x1.Set(V.get() + j * n, n, false);
    xscale.get()[j] = 1.0 / GetEigenvectorNorm(x1, y1);
    res.get()[j] = GetResidualNorm(eig.get()[j], x1, y1) / linalg::Norml2(comm, x1);
  }
}

// EPS specific methods.

ArpackEPSSolver::ArpackEPSSolver(MPI_Comm comm, int print)
  : ArpackEigenvalueSolver(comm, print)
{
  opK = opM = nullptr;
  normK = normM = 0.0;
}

void ArpackEPSSolver::SetOperators(const ComplexOperator &K, const ComplexOperator &M,
                                   EigenvalueSolver::ScaleType type)
{
  MFEM_VERIFY(!opK || K.Height() == n, "Invalid modification of eigenvalue problem size!");
  bool first = (opK == nullptr);
  opK = &K;
  opM = &M;
  if (first && type != ScaleType::NONE)
  {
    normK = linalg::SpectralNorm(comm, *opK, opK->IsReal());
    normM = linalg::SpectralNorm(comm, *opM, opM->IsReal());
    MFEM_VERIFY(normK >= 0.0 && normM >= 0.0, "Invalid matrix norms for EPS scaling!");
    if (normK > 0 && normM > 0.0)
    {
      gamma = normK / normM;  // Store γ² for linear problem
      delta = 2.0 / normK;
    }
  }

  // Set up workspace.
  x1.SetSize(opK->Height());
  y1.SetSize(opK->Height());
  z1.SetSize(opK->Height());
  x1.UseDevice(true);
  y1.UseDevice(true);
  z1.UseDevice(true);
  n = opK->Height();
}

int ArpackEPSSolver::Solve()
{
  // Set some defaults (default maximum iterations from SLEPc).
  CheckParameters();
  HYPRE_BigInt N = linalg::GlobalSize(comm, z1);
  if (ncv > N)
  {
    ncv = mfem::internal::to_int(N);
  }
  if (arpack_it <= 0)
  {
    arpack_it = std::max(300, mfem::internal::to_int(2 * N / ncv));
  }

  // Initialize if user did not provide an initial space.
  if (!r)
  {
    r = std::make_unique<std::complex<double>[]>(n);
    info = 0;
  }
  if (!info)
  {
    std::fill(r.get(), r.get() + n, 0.0);
  }

  // Allocate Arnoldi basis for the problem.
  if (!V)
  {
    V = std::make_unique<std::complex<double>[]>(n * ncv);
  }

  // Allocate storage for eigenvalues and residual norms.
  if (!eig)
  {
    eig = std::make_unique<std::complex<double>[]>(nev + 1);
    perm = std::make_unique<int[]>(nev);
  }

  // Solve the generalized eigenvalue problem.
  int num_conv = SolveInternal(n, r.get(), V.get(), eig.get(), perm.get());

  // Compute the eigenpair residuals: || (K - λ M) x ||₂ for eigenvalue λ.
  RescaleEigenvectors(std::min(num_conv, nev));

  // Reset for next solve.
  info = 0;
  return num_conv;
}

void ArpackEPSSolver::ApplyOp(const std::complex<double> *px,
                              std::complex<double> *py) const
{
  // Case 1: No spectral transformation (opInv = M⁻¹)
  //               y = M⁻¹ K x .
  // Case 2: Shift-and-invert spectral transformation (opInv = (K - σ M)⁻¹)
  //               y = (K - σ M)⁻¹ M x .
  // The input pointers are always to host memory (ARPACK runs on host).
  x1.Set(px, n, false);
  if (!sinvert)
  {
    opK->Mult(x1, z1);
    opInv->Mult(z1, y1);
    y1 *= 1.0 / gamma;
  }
  else
  {
    opM->Mult(x1, z1);
    opInv->Mult(z1, y1);
    y1 *= gamma;
  }
  if (opProj)
  {
    // Mpi::Print(" Before projection: {:e}\n", linalg::Norml2(comm, y1));
    opProj->Mult(y1);
    // Mpi::Print(" After projection: {:e}\n", linalg::Norml2(comm, y1));
  }
  y1.Get(py, n, false);
}

void ArpackEPSSolver::ApplyOpB(const std::complex<double> *px,
                               std::complex<double> *py) const
{
  MFEM_VERIFY(opB, "No B operator for weighted inner product in ARPACK solve!");
  x1.Set(px, n, false);
  opB->Mult(x1.Real(), y1.Real());
  opB->Mult(x1.Imag(), y1.Imag());
  y1 *= delta * gamma;
  y1.Get(py, n, false);
}

double ArpackEPSSolver::GetResidualNorm(std::complex<double> l, const ComplexVector &x,
                                        ComplexVector &r) const
{
  // Compute the i-th eigenpair residual: || (K - λ M) x ||₂ for eigenvalue λ.
  opK->Mult(x, r);
  opM->AddMult(x, r, -l);
  return linalg::Norml2(comm, r);
}

double ArpackEPSSolver::GetBackwardScaling(std::complex<double> l) const
{
  // Make sure not to use norms from scaling as this can be confusing if they are different.
  // Note that SLEPc uses ||.||∞, not the 2-norm.
  if (normK <= 0.0)
  {
    normK = linalg::SpectralNorm(comm, *opK, opK->IsReal());
  }
  if (normM <= 0.0)
  {
    normM = linalg::SpectralNorm(comm, *opM, opM->IsReal());
  }
  return normK + std::abs(l) * normM;
}

// PEP specific methods.

ArpackPEPSolver::ArpackPEPSolver(MPI_Comm comm, int print)
  : ArpackEigenvalueSolver(comm, print)
{
  opK = opC = opM = nullptr;
  normK = normC = normM = 0.0;
}

void ArpackPEPSolver::AddPoleTerms(const ComplexOperator &B,
                                   const std::vector<std::complex<double>> &poles,
                                   const std::vector<std::complex<double>> &coeffs)
{
  MFEM_VERIFY(!opK, "The rational terms of ArpackPEPSolver must be added before its "
                    "problem (SetOperators)!");
  rational.Add(B, poles, coeffs);
  for (std::size_t j = 0; j < poles.size(); j++)
  {
    xa.emplace_back(B.Height()).UseDevice(true);
    ya.emplace_back(B.Height()).UseDevice(true);
  }
}

void ArpackPEPSolver::SetOperators(const ComplexOperator &K, const ComplexOperator &M,
                                   EigenvalueSolver::ScaleType type)
{
  SetOperatorsImpl(K, nullptr, M, type);
}

void ArpackPEPSolver::SetOperators(const ComplexOperator &K, const ComplexOperator &C,
                                   const ComplexOperator &M,
                                   EigenvalueSolver::ScaleType type)
{
  SetOperatorsImpl(K, &C, M, type);
}

void ArpackPEPSolver::SetOperatorsImpl(const ComplexOperator &K, const ComplexOperator *C,
                                       const ComplexOperator &M,
                                       EigenvalueSolver::ScaleType type)
{
  MFEM_VERIFY(!opK || K.Height() == n, "Invalid modification of eigenvalue problem size!");
  bool first = (opK == nullptr);
  opK = &K;
  opC = C;
  opM = &M;
  if (first && type != ScaleType::NONE)
  {
    normK = linalg::SpectralNorm(comm, *opK, opK->IsReal());
    normC = opC ? linalg::SpectralNorm(comm, *opC, opC->IsReal()) : 0.0;
    normM = linalg::SpectralNorm(comm, *opM, opM->IsReal());
    MFEM_VERIFY(normK >= 0.0 && normC >= 0.0 && normM >= 0.0,
                "Invalid matrix norms for PEP scaling!");
    if (normK > 0 && normC >= 0.0 && normM > 0.0)
    {
      gamma = std::sqrt(normK / normM);
      delta = 2.0 / (normK + gamma * normC);
    }
  }

  // Set up workspace.
  x1.SetSize(opK->Height());
  x2.SetSize(opK->Height());
  y1.SetSize(opK->Height());
  y2.SetSize(opK->Height());
  z1.SetSize(opK->Height());
  x1.UseDevice(true);
  x2.UseDevice(true);
  y1.UseDevice(true);
  y2.UseDevice(true);
  z1.UseDevice(true);
  n = opK->Height();
}

int ArpackPEPSolver::Solve()
{
  // Set some defaults (from SLEPc ARPACK interface). The problem size is the size of the
  // block linearized problem: two blocks, and one more for each pole of the rational
  // terms.
  CheckParameters();
  rational.CheckShift(sinvert, sigma);
  const int nb = 2 + static_cast<int>(xa.size());
  HYPRE_BigInt N = linalg::GlobalSize(comm, z1);
  if (ncv > nb * N)
  {
    ncv = mfem::internal::to_int(nb * N);
  }
  if (arpack_it <= 0)
  {
    arpack_it = std::max(300, mfem::internal::to_int(2 * nb * N / ncv));
  }

  // Initialize if user did not provide an initial space.
  if (!r)
  {
    r = std::make_unique<std::complex<double>[]>(n);
    info = 0;
  }
  if (!info)
  {
    std::fill(r.get(), r.get() + n, 0.0);
  }
  const std::size_t nl = static_cast<std::size_t>(nb) * n;
  auto s = std::make_unique<std::complex<double>[]>(nl);
  std::copy(r.get(), r.get() + n, s.get());
  std::fill(s.get() + n, s.get() + nl, 0.0);

  // Allocate Arnoldi basis for original and linearized problem.
  if (!V)
  {
    V = std::make_unique<std::complex<double>[]>(n * ncv);
  }
  auto W = std::make_unique<std::complex<double>[]>(nl * ncv);

  // Allocate storage for eigenvalues and residual norms.
  if (!eig)
  {
    eig = std::make_unique<std::complex<double>[]>(nev + 1);
    perm = std::make_unique<int[]>(nev);
  }

  // Solve the linearized eigenvalue problem.
  int num_conv = SolveInternal(nb * n, s.get(), W.get(), eig.get(), perm.get());

  // Extract the eigenvector from the linearized problem and compute the eigenpair
  // residuals: || T(λ) x ||₂ for eigenvalue λ. For the linearized problem, select the most
  // accurate x for y = [x₁; x₂; ...]. Or, just take x = x₁.
  for (int i = 0; i < nev; i++)
  {
    std::copy(W.get() + i * nl, W.get() + i * nl + n, V.get() + i * n);
  }
  RescaleEigenvectors(std::min(num_conv, nev));

  // Reset for next solve.
  info = 0;
  return num_conv;
}

void ArpackPEPSolver::ApplyOp(const std::complex<double> *px,
                              std::complex<double> *py) const
{
  // Case 1: No spectral transformation (opInv = M⁻¹)
  //               y = L₁⁻¹ L₀ x .
  // Case 2: Shift-and-invert spectral transformation (opInv = P(σ)⁻¹)
  //               y = (L₀ - σ L₁)⁻¹ L₁ x .
  // With:
  //               L₀ = [ -K  0 ]    L₁ = [ C  M ]
  //                    [  0  M ] ,       [ M  0 ] .
  // With rational terms (shift-and-invert only), each pole pⱼ adds an auxiliary block
  // aⱼ = λ² / (γ (λ - pⱼ)) x to the vector [x; λ / γ x]. Eliminating these blocks leaves
  // the solve with T(σ) = P(σ) + Σⱼ cⱼ σ² / (σ - pⱼ) Bⱼ and adds to its right-hand side
  //               Σⱼ cⱼ / (σ - pⱼ) Bⱼ (σ x₁ + γ x₂ - γ aⱼ) ,
  // and the auxiliary blocks of the result are (σ y₂ + γ x₂ - γ aⱼ) / (σ - pⱼ).
  // The input pointers are always to host memory (ARPACK runs on host).
  x1.Set(px, n, false);
  x2.Set(px + n, n, false);
  for (std::size_t k = 0; k < xa.size(); k++)
  {
    xa[k].Set(px + (2 + k) * n, n, false);
  }
  if (!sinvert)
  {
    MFEM_VERIFY(xa.empty(),
                "ArpackPEPSolver with rational terms requires shift-and-invert!");
    y1 = x2;
    if (opProj)
    {
      // Mpi::Print(" Before projection: {:e}\n", linalg::Norml2(comm, y1));
      opProj->Mult(y1);
      // Mpi::Print(" Before projection: {:e}\n", linalg::Norml2(comm, y1));
    }

    opK->Mult(x1, z1);
    if (opC)
    {
      opC->AddMult(x2, z1, gamma + 0.0i);
    }
    opInv->Mult(z1, y2);
    y2 *= -1.0 / (gamma * gamma);
    if (opProj)
    {
      // Mpi::Print(" Before projection: {:e}\n", linalg::Norml2(comm, y2));
      opProj->Mult(y2);
      // Mpi::Print(" Before projection: {:e}\n", linalg::Norml2(comm, y2));
    }
  }
  else
  {
    y2.AXPBYPCZ(sigma, x1, gamma, x2, 0.0);  // Just temporarily
    opM->Mult(y2, z1);
    if (opC)
    {
      opC->AddMult(x1, z1, 1.0 + 0.0i);
    }
    if (!xa.empty())
    {
      const auto s = sigma;
      const auto g = gamma;
      rational.AddMult(
          y2, [s](std::complex<double> c, std::complex<double> p) { return c / (s - p); },
          z1);
      rational.AddMult(
          xa, [s, g](std::complex<double> c, std::complex<double> p)
          { return -g * c / (s - p); }, z1);
    }
    opInv->Mult(z1, y1);
    y1 *= -gamma;
    if (opProj)
    {
      // Mpi::Print(" Before projection: {:e}\n", linalg::Norml2(comm, y1));
      opProj->Mult(y1);
      // Mpi::Print(" Before projection: {:e}\n", linalg::Norml2(comm, y1));
    }

    y2.AXPBYPCZ(sigma / gamma, y1, 1.0, x1, 0.0);
    if (opProj)
    {
      // Mpi::Print(" Before projection: {:e}\n", linalg::Norml2(comm, y2));
      opProj->Mult(y2);
      // Mpi::Print(" Before projection: {:e}\n", linalg::Norml2(comm, y2));
    }
    for (std::size_t k = 0; k < xa.size(); k++)
    {
      const std::complex<double> d = sigma - rational.Pole(k);
      ya[k].AXPBYPCZ(sigma / d, y2, gamma / d, x2, 0.0);
      ya[k].AXPY(-gamma / d, xa[k]);
    }
    rational.Mask(ya);
  }
  y1.Get(py, n, false);
  y2.Get(py + n, n, false);
  for (std::size_t k = 0; k < ya.size(); k++)
  {
    ya[k].Get(py + (2 + k) * n, n, false);
  }
}

void ArpackPEPSolver::ApplyOpB(const std::complex<double> *px,
                               std::complex<double> *py) const
{
  MFEM_VERIFY(opB, "No B operator for weighted inner product in ARPACK solve!");
  x1.Set(px, n, false);
  x2.Set(px + n, n, false);
  opB->Mult(x1.Real(), y1.Real());
  opB->Mult(x1.Imag(), y1.Imag());
  opB->Mult(x2.Real(), y2.Real());
  opB->Mult(x2.Imag(), y2.Imag());
  y1 *= delta * gamma * gamma;
  y2 *= delta * gamma * gamma;
  y1.Get(py, n, false);
  y2.Get(py + n, n, false);
  for (std::size_t k = 0; k < xa.size(); k++)
  {
    // The auxiliary blocks use the (scaled) Euclidean inner product.
    ya[k].Set(px + (2 + k) * n, n, false);
    ya[k] *= delta * gamma * gamma;
    ya[k].Get(py + (2 + k) * n, n, false);
  }
}

double ArpackPEPSolver::GetResidualNorm(std::complex<double> l, const ComplexVector &x,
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
  return linalg::Norml2(comm, r);
}

double ArpackPEPSolver::GetBackwardScaling(std::complex<double> l) const
{
  // Make sure not to use norms from scaling as this can be confusing if they are different.
  // Note that SLEPc uses ||.||∞, not the 2-norm.
  if (normK <= 0.0)
  {
    normK = linalg::SpectralNorm(comm, *opK, opK->IsReal());
  }
  if (normC <= 0.0 && opC)
  {
    normC = linalg::SpectralNorm(comm, *opC, opC->IsReal());
  }
  if (normM <= 0.0)
  {
    normM = linalg::SpectralNorm(comm, *opM, opM->IsReal());
  }
  double t = std::abs(l);
  return normK + t * normC + t * t * normM;
}

}  // namespace palace::arpack

#endif
