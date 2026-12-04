// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_RAP_HPP
#define PALACE_LINALG_RAP_HPP

#include <array>
#include <memory>
#include <mfem.hpp>
#include "fem/fespace.hpp"
#include "linalg/hypre.hpp"
#include "linalg/operator.hpp"
#include "linalg/vector.hpp"

namespace palace
{

namespace ceed
{

struct ElementMatrixCombination;

}  // namespace ceed

//
// A parallel operator represented by RAP constructed through the actions of R, A, and P,
// usually with R = Pᵀ, and with possible eliminated essential BC. Here R and P are the
// parallel restriction and prolongation matrices.
//

// Real-valued RAP operator.
class ParOperator : public Operator
{
private:
  // Storage and access for the local operator.
  std::unique_ptr<Operator> data_A;
  const Operator *A;

  // Finite element spaces for parallel prolongation and restriction.
  const FiniteElementSpace &trial_fespace, &test_fespace;
  const bool use_R;

  // Lists of constrained essential boundary true dofs for elimination.
  mfem::Array<int> dbc_tdof_list;

  // Diagonal policy for constrained true dofs.
  DiagonalPolicy diag_policy = DiagonalPolicy::DIAG_ZERO;

  // Assembled operator as a parallel Hypre matrix. If assembled, the local operator is not
  // deleted.
  mutable std::unique_ptr<mfem::HypreParMatrix> RAP;

  // Optional assembled true-dof term added to RAP, with the essential true dofs eliminated.
  std::unique_ptr<mfem::HypreParMatrix> B;

  // Single-precision approximation of the local operator, and the operator applying it
  // (see UseSinglePrecision).
  class SinglePrecisionOperator;
  std::unique_ptr<Operator> A_single, op_single;

  // Helper methods for operator application.
  void RestrictionMatrixMult(const Vector &ly, Vector &ty) const;
  void RestrictionMatrixMultTranspose(const Vector &ty, Vector &ly) const;
  Vector &GetTestLVector() const;
  void MultWith(const Operator &local, const Vector &x, Vector &y) const;
  void AddMultWith(const Operator &local, const Vector &x, Vector &y, double a) const;

  ParOperator(std::unique_ptr<Operator> &&dA, const Operator *pA,
              const FiniteElementSpace &trial_fespace,
              const FiniteElementSpace &test_fespace, bool test_restrict);

  // Products with the prolongation of the space of a square operator with the essential
  // true dofs eliminated (see FiniteElementSpace::GetMaskedProlongation), or nullptr when
  // the prolongation is not a hypre::HypreProlongation.
  mutable const hypre::MaskedProlongation *masked_P = nullptr;
  const hypre::MaskedProlongation *GetMaskedProlongation() const;

  // Forward applications of local operators of element matrices directly on the true dofs
  // and the extra dofs of the masked prolongation (see ceed::AddMultMapped), and their
  // extra-dof vectors. Returns false (doing nothing) when not applicable.
  mutable Vector mapped_x, mapped_y;
  bool MappedMult(const Operator &local, const Vector &x, Vector &y, bool add,
                  double a) const;

public:
  // Construct the parallel operator, inheriting ownership of the local operator.
  ParOperator(std::unique_ptr<Operator> &&A, const FiniteElementSpace &trial_fespace,
              const FiniteElementSpace &test_fespace, bool test_restrict);
  ParOperator(std::unique_ptr<Operator> &&A, const FiniteElementSpace &fespace)
    : ParOperator(std::move(A), fespace, fespace, false)
  {
  }

  // Non-owning constructors.
  ParOperator(const Operator &A, const FiniteElementSpace &trial_fespace,
              const FiniteElementSpace &test_fespace, bool test_restrict);
  ParOperator(const Operator &A, const FiniteElementSpace &fespace)
    : ParOperator(A, fespace, fespace, false)
  {
  }

  // Get access to the underlying local (L-vector) operator.
  const Operator &LocalOperator() const { return *A; }

  // Get the associated MPI communicator.
  MPI_Comm GetComm() const { return trial_fespace.GetComm(); }

  // Accessor for trial finite element space.
  const FiniteElementSpace &TrialFiniteElementSpace() const { return trial_fespace; }

  // Accessor for test finite element space.
  const FiniteElementSpace &TestFiniteElementSpace() const { return test_fespace; }

  // Set essential boundary condition true dofs for square operators.
  void SetEssentialTrueDofs(const mfem::Array<int> &tdof_list, DiagonalPolicy policy);

  // Get the essential boundary condition true dofs associated with the operator. May be
  // nullptr.
  const mfem::Array<int> *GetEssentialTrueDofs() const
  {
    return dbc_tdof_list.Size() ? &dbc_tdof_list : nullptr;
  }

  // Get the diagonal policy that was most recently used. If there are no essential dofs,
  // and thus no valid policy, will error.
  DiagonalPolicy GetDiagonalPolicy() const;

  // Add an assembled true-dof matrix to the operator, for terms which are not assembled
  // with libCEED (such as the sheet terms of two-sided superconductor films on a broken
  // space). Its rows and columns at the essential true dofs are eliminated, so call after
  // SetEssentialTrueDofs. The term is applied with the operator, added to its diagonal, and
  // added to the assembled matrix.
  void AddParallelMatrix(const mfem::HypreParMatrix &B_);

  // Eliminate essential true dofs from the RHS vector b, using the essential boundary
  // condition values in x.
  void EliminateRHS(const Vector &x, Vector &b) const;

  // Assemble the operator as a parallel sparse matrix. The memory associated with the
  // local operator is free'd.
  mfem::HypreParMatrix &ParallelAssemble(bool skip_zeros = false) const;

  // Steal the assembled parallel sparse matrix.
  std::unique_ptr<mfem::HypreParMatrix> StealParallelAssemble(bool skip_zeros = false) const
  {
    ParallelAssemble(skip_zeros);
    return std::move(RAP);
  }

  // Assemble a single-precision approximation of the local operator (see
  // ceed::CreateSinglePrecisionOperator), for forward applications whose input and result
  // tolerate a relative error of about 1e-7, such as the search directions of Chebyshev
  // smoothers. Requires a square operator. Returns the bytes of its new element matrices on
  // this process (zero if the local operator has no such approximation).
  std::size_t UseSinglePrecision();

  // The operator applying the single-precision approximation of the local operator with
  // the prolongation, restriction, essential boundary conditions and assembled terms of
  // this operator in forward applications (transposes are exact), or nullptr if there is
  // none (see UseSinglePrecision).
  const Operator *GetSinglePrecisionOperator() const { return op_single.get(); }

  void AssembleDiagonal(Vector &diag) const override;

  void Mult(const Vector &x, Vector &y) const override;

  void MultTranspose(const Vector &x, Vector &y) const override;

  void AddMult(const Vector &x, Vector &y, const double a = 1.0) const override;

  void AddMultTranspose(const Vector &x, Vector &y, const double a = 1.0) const override;
};

// Complex-valued RAP operator.
class ComplexParOperator : public ComplexOperator
{
private:
  // Storage and access for the local operator.
  std::unique_ptr<ComplexWrapperOperator> data_A;
  const ComplexWrapperOperator *A;

  // Finite element spaces for parallel prolongation and restriction.
  const FiniteElementSpace &trial_fespace, &test_fespace;
  const bool use_R;

  // Lists of constrained essential boundary true dofs for elimination.
  mfem::Array<int> dbc_tdof_list;

  // Diagonal policy for constrained true dofs.
  Operator::DiagonalPolicy diag_policy = Operator::DiagonalPolicy::DIAG_ZERO;

  // Real and imaginary parts of the operator as non-owning ParOperator objects.
  std::unique_ptr<ParOperator> RAPr, RAPi;

  // Single-precision approximation of the local operator, and the operator applying it
  // (see UseSinglePrecision).
  class SinglePrecisionOperator;
  std::unique_ptr<ComplexOperator> A_single, op_single;

  // Diagonal returned by AssembleDiagonal, if set (see SetAssembledDiagonal).
  std::unique_ptr<ComplexVector> assembled_diag;

  // Helper methods for operator application.
  void RestrictionMatrixMult(const ComplexVector &ly, ComplexVector &ty) const;
  void RestrictionMatrixMultTranspose(const ComplexVector &ty, ComplexVector &ly) const;
  ComplexVector &GetTestLVector() const;
  void MultWith(const ComplexOperator &local, const ComplexVector &x,
                ComplexVector &y) const;
  void AddMultWith(const ComplexOperator &local, const ComplexVector &x, ComplexVector &y,
                   std::complex<double> a) const;

  ComplexParOperator(std::unique_ptr<Operator> &&dAr, std::unique_ptr<Operator> &&dAi,
                     const Operator *pAr, const Operator *pAi,
                     const FiniteElementSpace &trial_fespace,
                     const FiniteElementSpace &test_fespace, bool test_restrict);

  // See ParOperator::GetMaskedProlongation and ParOperator::MappedMult.
  mutable const hypre::MaskedProlongation *masked_P = nullptr;
  const hypre::MaskedProlongation *GetMaskedProlongation() const;
  mutable ComplexVector mapped_x, mapped_y;
  bool MappedMult(const ComplexOperator &local, const ComplexVector &x, ComplexVector &y,
                  bool add, double a) const;

public:
  // Construct the complex-valued parallel operator from the separate real and imaginary
  // parts, inheriting ownership of the local operator. Owned CEED operators may be
  // specialized: finalize them before construction and keep their structure and
  // multiplicity unchanged afterward. Their passive QData values may still be updated.
  ComplexParOperator(std::unique_ptr<Operator> &&Ar, std::unique_ptr<Operator> &&Ai,
                     const FiniteElementSpace &trial_fespace,
                     const FiniteElementSpace &test_fespace, bool test_restrict);
  ComplexParOperator(std::unique_ptr<Operator> &&Ar, std::unique_ptr<Operator> &&Ai,
                     const FiniteElementSpace &fespace)
    : ComplexParOperator(std::move(Ar), std::move(Ai), fespace, fespace, false)
  {
  }

  // Non-owning constructors.
  ComplexParOperator(const Operator *Ar, const Operator *Ai,
                     const FiniteElementSpace &trial_fespace,
                     const FiniteElementSpace &test_fespace, bool test_restrict);
  ComplexParOperator(const Operator *Ar, const Operator *Ai,
                     const FiniteElementSpace &fespace)
    : ComplexParOperator(Ar, Ai, fespace, fespace, false)
  {
  }

  const Operator *Real() const override { return RAPr.get(); }
  const Operator *Imag() const override { return RAPi.get(); }

  // Get access to the underlying local (L-vector) operator.
  const ComplexOperator &LocalOperator() const { return *A; }

  // Get the associated MPI communicator.
  MPI_Comm GetComm() const { return trial_fespace.GetComm(); }

  // Accessor for trial finite element space.
  const FiniteElementSpace &TrialFiniteElementSpace() const { return trial_fespace; }

  // Accessor for test finite element space.
  const FiniteElementSpace &TestFiniteElementSpace() const { return test_fespace; }

  // Set essential boundary condition true dofs for square operators.
  void SetEssentialTrueDofs(const mfem::Array<int> &tdof_list,
                            Operator::DiagonalPolicy policy);

  // Get the essential boundary condition true dofs associated with the operator. May be
  // nullptr.
  const mfem::Array<int> *GetEssentialTrueDofs() const
  {
    return dbc_tdof_list.Size() ? &dbc_tdof_list : nullptr;
  }

  // Get the diagonal policy that was most recently used. If there are no essential dofs,
  // and thus no valid policy, will error.
  Operator::DiagonalPolicy GetDiagonalPolicy() const;

  // Assemble a single-precision approximation of the local operator (see
  // ceed::CreateSinglePrecisionOperator), for forward applications whose input and result
  // tolerate a relative error of about 1e-7, such as the search directions of Chebyshev
  // smoothers. Requires a square operator. Returns the bytes of its new element matrices on
  // this process (zero if the local operator has no such approximation), and optionally
  // the number of local imaginary terms which the approximation leaves out. With a
  // combination of terms of which the local operator is the sum, the element matrices are
  // formed from those of the terms where possible (see ceed::ElementMatrixTerms).
  std::size_t UseSinglePrecision(int *dropped = nullptr,
                                 const ceed::ElementMatrixCombination *comb = nullptr);

  // The operator applying the single-precision approximation of the local operator with
  // the prolongation, restriction and essential boundary conditions of this operator in
  // forward applications (transposes are exact), or nullptr if there is none (see
  // UseSinglePrecision).
  const ComplexOperator *GetSinglePrecisionOperator() const { return op_single.get(); }

  // Return the given diagonal (with the eliminated essential true dofs) from
  // AssembleDiagonal instead of assembling it, for a diagonal known to be the same.
  void SetAssembledDiagonal(ComplexVector &&diag)
  {
    assembled_diag = std::make_unique<ComplexVector>(std::move(diag));
  }

  void AssembleDiagonal(ComplexVector &diag) const override;

  void Mult(const ComplexVector &x, ComplexVector &y) const override;

  void MultTranspose(const ComplexVector &x, ComplexVector &y) const override;

  void MultHermitianTranspose(const ComplexVector &x, ComplexVector &y) const override;

  // Apply several real local operators (on the L-vectors of the spaces of this operator, as
  // the real and imaginary parts of the local operators of ComplexParOperator objects on
  // the same spaces) to x with one prolongation: y[k] = Pᵀ A[k] P x, with zero entries at
  // the essential true dofs.
  void MultLocal(const std::vector<const Operator *> &A, const ComplexVector &x,
                 const std::vector<ComplexVector *> &y) const;

  void AddMult(const ComplexVector &x, ComplexVector &y,
               const std::complex<double> a = 1.0) const override;

  void AddMultTranspose(const ComplexVector &x, ComplexVector &y,
                        const std::complex<double> a = 1.0) const override;

  void AddMultHermitianTranspose(const ComplexVector &x, ComplexVector &y,
                                 const std::complex<double> a = 1.0) const override;
};

// Combine a collection of ParOperator into a weighted summation. If set_essential is true,
// extract the essential dofs from the operator array, and apply to the summed operator.
// Requires explicit instantiation.
template <std::size_t N>
std::unique_ptr<ParOperator>
BuildParSumOperator(const std::array<double, N> &coeff,
                    const std::array<const ParOperator *, N> &ops,
                    bool set_essential = true);

// Combine a collection of ComplexParOperator into a weighted summation. If set_essential is
// true, extract the essential dofs from the operator array, and apply to the summed
// operator. Requires explicit instantiation.
template <std::size_t N>
std::unique_ptr<ComplexParOperator>
BuildParSumOperator(const std::array<std::complex<double>, N> &coeff,
                    const std::array<const ComplexParOperator *, N> &ops,
                    bool set_essential = true);

// Runtime-sized overload for when the number of summands is not known at compile time
// (e.g. a variable number of frozen seed-correction terms in the NLEPS interpolation).
std::unique_ptr<ComplexParOperator>
BuildParSumOperator(const std::vector<std::complex<double>> &coeff,
                    const std::vector<const ComplexParOperator *> &ops,
                    bool set_essential = true);

// Runtime-sized dispatcher taking abstract ComplexOperator pointers (each must be a
// ComplexParOperator underneath).
std::unique_ptr<ComplexParOperator>
BuildParSumOperator(const std::vector<std::complex<double>> &coeff,
                    const std::vector<const ComplexOperator *> &ops,
                    bool set_essential = true);

// Build (Σ coeff[i]·ops[i]) + A2, where A2 may be matrix-free (e.g. the wave-port modal
// correction) and would otherwise be dropped by BuildParSumOperator's dynamic_cast. A
// sparse ComplexParOperator A2 folds into the sum directly; an abstract ComplexOperator is
// appended via a non-owning SumComplexOperator. Mirrors SpaceOperator::GetSystemMatrix.
std::unique_ptr<ComplexOperator>
BuildOperatorWithA2(const std::vector<std::complex<double>> &coeff,
                    const std::vector<const ComplexOperator *> &ops,
                    const ComplexOperator *A2);

// Dispatcher to convert initializer list or C arrays into std::array whilst deducing sizes
// and types.
template <std::size_t N, typename ScalarType, typename OperType>
std::unique_ptr<std::conditional_t<std::is_base_of_v<ComplexOperator, OperType>,
                                   ComplexParOperator, ParOperator>>
BuildParSumOperator(ScalarType (&&coeff_in)[N], const OperType *(&&ops_in)[N],
                    bool set_essential = true);

namespace linalg
{

// Construct a HypreParMatrix with only a diagonal block, which it takes ownership of, and
// the given global sizes and partitions of rows and columns (in the format of
// mfem::ParFiniteElementSpace::GetDofOffsets, referenced by the matrix).
std::unique_ptr<mfem::HypreParMatrix>
BlockDiagonalParMatrix(MPI_Comm comm, HYPRE_BigInt global_rows, HYPRE_BigInt global_cols,
                       HYPRE_BigInt *row_starts, HYPRE_BigInt *col_starts,
                       std::unique_ptr<mfem::SparseMatrix> &&diag);

// Pᵀ A P, computed as Pᵀ (A P), which unlike hypre_ParCSRMatrixRAPKT supports processes
// with more columns of P than rows of A and no off-diagonal columns of A P (as for the
// true DOFs of broken spaces).
std::unique_ptr<mfem::HypreParMatrix> RAP(const mfem::HypreParMatrix &A,
                                          const mfem::HypreParMatrix &P);

}  // namespace linalg

}  // namespace palace

#endif  // PALACE_LINALG_RAP_HPP
