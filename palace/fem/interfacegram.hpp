// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_FEM_INTERFACE_GRAM_HPP
#define PALACE_FEM_INTERFACE_GRAM_HPP

#include <array>
#include <cstddef>
#include <unordered_map>
#include <vector>
#include <mfem.hpp>

namespace palace
{

//
// The two kernels of the batched interface Gram (the response matrices of N source fields
// over the samples of an interface, SurfacePostOperator::
// GetInterfaceElectricFieldEnergyMatrices). Each gives MFEM's result bit for bit.
//

// The vector shapes of a volume element at a reference point, computed once and reused by
// the evaluations of every field of the same space at that point: the batched Gram
// evaluates its N source fields at each sample through N coefficients, and without the
// cache each of them computes the same shapes again (FiniteElement::CalcVShape).
//
// A shape is reused only for the same space, the same element (local or face neighbour)
// and the same reference point (bit for bit): the shapes are then a function of the mesh
// alone, and the transformation of each coefficient is built from the same data by the same
// code. The cache also keeps each field's local data on the last elements (its dofs
// gathered and transformed: a function of the field, the space and the element alone), so
// that the samples of one element gather a field once. The cache is for one pass over a
// fixed mesh and fixed fields: it is made by that pass and dropped with it.
class ElementVectorShapeCache
{
private:
  struct Slot
  {
    const mfem::ParFiniteElementSpace *fespace = nullptr;
    int element = -1;
    double point[3] = {0.0, 0.0, 0.0};
    mfem::DenseMatrix shape;
  };
  // Up to four shapes a sample: the two sides of a face, for the field and for a recovered
  // flux in another space. Further keys only recompute; they do not change a value.
  std::array<Slot, 4> slots;
  std::size_t next = 0;
  std::size_t computed = 0, reused = 0;
  // The local data of each field on up to four elements (local or face neighbour), by the
  // field's number: its address, numbered in the order first seen.
  struct LocalData
  {
    const mfem::ParFiniteElementSpace *fespace = nullptr;
    int element = -1;
    std::vector<mfem::Vector> data;
    std::vector<char> held;  // Whether data holds the field of the number
  };
  std::array<LocalData, 4> local_data;
  std::size_t next_local = 0;
  std::unordered_map<const mfem::ParGridFunction *, std::size_t> field_numbers;
  std::size_t gathered = 0, gathered_reused = 0;

public:
  // The value of U at the point of T: equal bit for bit to
  // U.GetVectorValue(T, T.GetIntPoint(), val) (MFEM's ParGridFunction::GetVectorValue: the
  // element's dofs, their transformation and the shapes' transposed product in its order).
  // T is a volume element transformation with its point set (local or face neighbour);
  // other transformations and scalar fields are passed to MFEM's call.
  void GetVectorValue(const mfem::ParGridFunction &U, mfem::ElementTransformation &T,
                      mfem::Vector &val);

  // Counts of shapes computed and reused (the tests read them).
  std::size_t Computed() const { return computed; }
  std::size_t Reused() const { return reused; }

  // Counts of fields' local data gathered and reused (the tests read them).
  std::size_t Gathered() const { return gathered; }
  std::size_t GatheredReused() const { return gathered_reused; }
};

// AAt += A A^T, equal bit for bit to mfem::AddMult_a_AAt(1.0, A, AAt). MFEM forms each
// entry as d = 0, then d += A(i, k) A(j, k) over k ascending, along the rows of a column-
// major A. Here the same products are added to the same sums in the same order (k
// ascending) by rank-one updates over the columns of A, four columns at a time, which read
// A contiguously. The final updates are MFEM's with a = 1 (a product by one is exact).
// Contraction: this file is compiled with the library's default floating-point options,
// as MFEM's densemat.cpp is; the unit test compares the two forms bit for bit.
void AddMultAAtByColumns(const mfem::DenseMatrix &A, mfem::DenseMatrix &AAt);

}  // namespace palace

#endif  // PALACE_FEM_INTERFACE_GRAM_HPP
