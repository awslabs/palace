// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_CUDSS_COMPLEX_HPP
#define PALACE_LINALG_CUDSS_COMPLEX_HPP

#include <mfem.hpp>

#if defined(MFEM_USE_CUDSS)

#include <memory>
#include "linalg/operator.hpp"
#include "linalg/solver.hpp"
#include "utils/labels.hpp"

namespace palace
{

//
// cuDSS sparse direct solver for complex-valued operators in complex arithmetic, whose
// factors need about half of the memory of the equivalent real-valued system of twice the
// size used by CuDSSSolver. Symmetric matrices are factored as complex symmetric (not
// Hermitian) matrices. Small entries are dropped as described for ComplexLocalCSR.
//
class CuDSSComplexSolver : public Solver<ComplexOperator>
{
private:
  MPI_Comm comm;
  MatrixSymmetry sym;
  bool drop_small_entries, reorder_reuse;
  int print;

  // cuDSS data structures and device buffers.
  struct Data;
  std::unique_ptr<Data> data;

public:
  CuDSSComplexSolver(MPI_Comm comm, MatrixSymmetry sym, bool drop_small_entries,
                     bool reorder_reuse, int print);
  ~CuDSSComplexSolver() override;

  void SetOperator(const ComplexOperator &op) override;

  void Mult(const ComplexVector &x, ComplexVector &y) const override;
};

}  // namespace palace

#endif

#endif  // PALACE_LINALG_CUDSS_COMPLEX_HPP
