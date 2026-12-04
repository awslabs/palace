// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LIBCEED_OPERATOR_HPP
#define PALACE_LIBCEED_OPERATOR_HPP

#include <memory>
#include <vector>
#include "fem/libceed/ceed.hpp"
#include "fem/mesh.hpp"
#include "linalg/operator.hpp"
#include "linalg/vector.hpp"

namespace palace
{

class FiniteElementSpace;

namespace hypre
{

class HypreCSRMatrix;

}  // namespace hypre

namespace ceed
{

//
// Wrapper class for libCEED's CeedOperator, supporting composite operator construction and
// application with multiple threads.
//
class Operator : public palace::Operator
{
protected:
  std::vector<CeedOperator> op, op_t;
  std::vector<CeedVector> u, v;
  Vector dof_multiplicity;
  mutable Vector temp;

public:
  // Element matrices of leaves applied in place of their partial assembly in forward
  // applications on CPUs, see UseElementAssembly.
  struct ElementAssembly;
  const ElementAssembly *GetElementAssembly() const { return ea.get(); }

protected:
  std::unique_ptr<ElementAssembly> ea;
  bool ea_single = false;
  void ElementAssemblyMult(const Vector &x, Vector &y, bool add) const;

public:
  Operator(int h, int w);
  ~Operator() override;

  CeedOperator operator[](std::size_t i) const { return op[i]; }

  auto Size() const { return op.size(); }

  void AddSubOperator(CeedOperator sub_op, CeedOperator sub_op_t = nullptr);

  void Finalize();

  void DestroyAssemblyData() const;

  void SetDofMultiplicity(Vector &&mult) { dof_multiplicity = std::move(mult); }

  // For forward applications on a CPU, apply the dense element matrices of small simplex
  // leaves instead of their partial assembly when that is cheaper for the given number of
  // right hand sides per application. Transposes, diagonal and full assembly keep using the
  // partially assembled leaves. Requires a finalized square operator with a single CEED
  // context. Returns whether any leaf is element assembled.
  bool UseElementAssembly(int num_rhs = 1);

  // Store the element matrices of UseElementAssembly in single precision (with the
  // arithmetic in double precision), for operators whose applications tolerate a relative
  // error of about 1e-7, such as the auxiliary space operators of the multigrid smoothers.
  // Call before UseElementAssembly.
  void SetElementAssemblySinglePrecision(bool single) { ea_single = single; }

  bool HasDofMultiplicity() const { return dof_multiplicity.Size() > 0; }

  void AssembleDiagonal(Vector &diag) const override;

  void Mult(const Vector &x, Vector &y) const override;

  void AddMult(const Vector &x, Vector &y, const double a = 1.0) const override;

  void MultTranspose(const Vector &x, Vector &y) const override;

  void AddMultTranspose(const Vector &x, Vector &y, const double a = 1.0) const override;
};

// A symmetric ceed::Operator replaces *MultTranspose with *Mult (by default, libCEED
// operators do not have a transpose operation).
class SymmetricOperator : public Operator
{
public:
  using Operator::Operator;

  void MultTranspose(const Vector &x, Vector &y) const override { Mult(x, y); }
  void AddMultTranspose(const Vector &x, Vector &y, double a = 1.0) const override
  {
    AddMult(x, y, a);
  }
};

// Wrap finalized, owned real/imaginary operators, packing compatible QData-assembled
// volume terms on CPU. Other terms and unsupported operators keep their original action.
// Compatible leaves assembled over an element subset of the given finite element space (the
// one both operators were assembled from) are packed over that subset, with the elements
// they leave out applied separately. The inputs must remain structurally unchanged and
// unrescaled after ownership transfer, including through retained aliases or raw CEED
// handles. Passive QData values remain shared and may be updated. Borrowed operators should
// use ComplexWrapperOperator.
std::unique_ptr<ComplexWrapperOperator>
CreateComplexOperator(std::unique_ptr<palace::Operator> &&Ar,
                      std::unique_ptr<palace::Operator> &&Ai,
                      const FiniteElementSpace &fespace);

// Approximation of the forward action of finalized square libCEED operators on CPUs, for
// inputs and results which tolerate a relative error of about 1e-7, such as the search
// directions of Chebyshev smoothers (see ChebyshevSmoother), whose application error is
// not amplified. Leaves of non-tensor elements with up to 84 nodes are applied through
// single-precision copies of their element matrices (the upper triangles of symmetric
// ones), with the orientations of their restrictions folded in and the arithmetic in
// double precision;
// the real and imaginary parts of a complex input are applied together, and real and
// imaginary leaves over the same elements in one pass. Leaves whose element matrices are
// already assembled (see Operator::UseElementAssembly) are applied through those, and the
// other leaves keep their own action. Volume leaves of the imaginary part whose element
// matrix entries are, in every row, at most 1e-6 times the largest entry of that row in the
// element-assembled leaves of the real part are left out: their contribution is then at
// the level of the single-precision rounding of the real part (for example, a small
// dielectric loss tangent of a mesh whose curl-curl terms dominate). The approximation
// follows in-place updates of the passive inputs of the leaves, like UseElementAssembly.
// Returns nullptr for unsupported operators or when no leaf would be applied in single
// precision. Optionally returns the bytes of the new single-precision element matrices
// and the number of imaginary leaves left out.
std::unique_ptr<palace::Operator>
CreateSinglePrecisionOperator(const palace::Operator &A, std::size_t *bytes = nullptr);
std::unique_ptr<ComplexOperator>
CreateSinglePrecisionOperator(const palace::Operator *Ar, const palace::Operator *Ai,
                              const FiniteElementSpace &fespace,
                              std::size_t *bytes = nullptr, int *dropped = nullptr);

// Assemble a ceed::Operator as a CSR matrix.
std::unique_ptr<hypre::HypreCSRMatrix> CeedOperatorFullAssemble(const Operator &op,
                                                                bool skip_zeros, bool set);

// Construct a coarse-level ceed::Operator, reusing the quadrature data and quadrature
// function from the fine-level operator. Only available for square, symmetric operators
// (same input and output spaces).
std::unique_ptr<Operator> CeedOperatorCoarsen(const Operator &op_fine,
                                              const FiniteElementSpace &fespace_coarse);

}  // namespace ceed

}  // namespace palace

#endif  // PALACE_LIBCEED_OPERATOR_HPP
