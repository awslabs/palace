// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_VECTOR_HPP
#define PALACE_LINALG_VECTOR_HPP

#include <array>
#include <complex>
#include <span>
#include <vector>
#include <mfem.hpp>
#include "utils/communication.hpp"

namespace palace
{

//
// Functionality extending mfem::Vector from MFEM, including basic functions for parallel
// vectors distributed across MPI processes.
//

using Vector = mfem::Vector;

// A complex-valued vector represented as two real vectors, one for each component.
class ComplexVector
{
private:
  Vector xr, xi;

public:
  // Create a vector with the given size.
  ComplexVector(int size = 0);

  // Copy constructor.
  ComplexVector(const ComplexVector &y);

  // Copy constructor from separately provided real and imaginary parts.
  ComplexVector(const Vector &yr, const Vector &yi);

  // Copy constructor from an array of complex values.
  // on_dev specifies if py is already on the device.
  ComplexVector(const std::complex<double> *py, int size, bool on_dev);

  // Create a vector referencing the memory of another vector, at the given base offset and
  // size.
  ComplexVector(Vector &y, int offset, int size);

  // Flag for runtime execution on the mfem::Device. See the documentation for mfem::Vector.
  void UseDevice(bool use_dev);
  bool UseDevice() const { return xr.UseDevice(); }

  // Return the size of the vector.
  int Size() const { return xr.Size(); }

  // Set the size of the vector. See the notes for Vector::SetSize for behavior in the cases
  // where the new size is less than or greater than Size() or Capacity().
  void SetSize(int size);

  // Set this vector to reference the memory of another vector, at the given base offset and
  // size.
  void MakeRef(Vector &y, int offset, int size);

  // Get access to the real and imaginary vector parts.
  const Vector &Real() const { return xr; }
  Vector &Real() { return xr; }
  const Vector &Imag() const { return xi; }
  Vector &Imag() { return xi; }

  // Set from a ComplexVector, without resizing.
  void Set(const ComplexVector &y);
  ComplexVector &operator=(const ComplexVector &y)
  {
    Set(y);
    return *this;
  }

  // Set from separately provided real and imaginary parts, without resizing.
  void Set(const Vector &yr, const Vector &yi);

  // Set from an array of complex values, without resizing.
  // on_dev specifies if py is already on the device.
  void Set(const std::complex<double> *py, int size, bool on_dev);

  // Copy the vector into an array of complex values.
  // on_dev specifies if py is already on the device.
  void Get(std::complex<double> *py, int size, bool on_dev) const;

  // Set all entries equal to s.
  ComplexVector &operator=(std::complex<double> s);
  ComplexVector &operator=(double s)
  {
    *this = std::complex<double>(s, 0.0);
    return *this;
  }

  // Scale all entries by s.
  ComplexVector &operator*=(std::complex<double> s);

  // Replace entries with their complex conjugate.
  void Conj();

  // Replace entries with their absolute value.
  void Abs();

  // Set all entries to their reciprocal.
  void Reciprocal();

  // In-place addition (*this) += alpha * x.
  void AXPY(std::complex<double> alpha, const ComplexVector &x);
  void Add(std::complex<double> alpha, const ComplexVector &x) { AXPY(alpha, x); }
  void Subtract(std::complex<double> alpha, const ComplexVector &x) { AXPY(-alpha, x); }
  ComplexVector &operator+=(const ComplexVector &x)
  {
    AXPY(1.0, x);
    return *this;
  }
  ComplexVector &operator-=(const ComplexVector &x)
  {
    AXPY(-1.0, x);
    return *this;
  }

  // In-place addition (*this) = alpha * x + beta * (*this).
  void AXPBY(std::complex<double> alpha, const ComplexVector &x, std::complex<double> beta);

  // In-place addition (*this) = alpha * x + beta * y + gamma * (*this).
  void AXPBYPCZ(std::complex<double> alpha, const ComplexVector &x,
                std::complex<double> beta, const ComplexVector &y,
                std::complex<double> gamma);

  static void AXPY(std::complex<double> alpha, const Vector &xr, const Vector &xi,
                   Vector &yr, Vector &yi);

  static void AXPBY(std::complex<double> alpha, const Vector &xr, const Vector &xi,
                    std::complex<double> beta, Vector &yr, Vector &yi);

  static void AXPBYPCZ(std::complex<double> alpha, const Vector &xr, const Vector &xi,
                       std::complex<double> beta, const Vector &yr, const Vector &yi,
                       std::complex<double> gamma, Vector &zr, Vector &zi);
};

// A stack-allocated vector with compile-time fixed size.
//
// StaticVector provides a Vector interface backed by stack memory instead of
// heap allocation. The size N is fixed at compile time, making it suitable for
// small vectors where performance and avoiding dynamic allocation are
// important.
//
// Template parameters:
// - N: The fixed size of the vector (number of elements)
//
// Notes:
// - Inherits from mfem::Vector, so can be used anywhere Vector is expected.
// - Memory is automatically managed (no new/delete needed).
// - Faster than dynamic Vector for small sizes due to stack allocation.
// - A fixed-size view of buff. Don't re-point, resize, swap or take ownership of its data
//   (SetData, SetSize, MakeRef, Swap, MakeDataOwner, ...); the destructor asserts in debug.
//
// Example usage:
//
// StaticVector<3> vec;  // 3D vector on stack
// vec[0] = 1.0;
// vec[1] = 2.0;
// vec[2] = 3.0;
//
// vec.Sum();
//
// You can also create StaticComplexVectors:
//
// StaticVector<3> vec_real, vec_imag;
// ComplexVector complex_vec(vec_real, vec_imag);
template <int N>
class StaticVector : public Vector
{
private:
  double buff[N];

public:
  StaticVector() : Vector() { SetDataAndSize(buff, N); }

  // The implicit copy constructor would heap-allocate instead of using buff.
  StaticVector(const StaticVector &other) : StaticVector() { Vector::operator=(other); }
  StaticVector &operator=(const StaticVector &other)
  {
    Vector::operator=(other);
    return *this;
  }

  ~StaticVector()
  {
    MFEM_ASSERT(GetData() == buff,
                "Buffer of StaticVector changed. This indicates a possible bug.");
    MFEM_ASSERT(Size() == N,
                "Size of StaticVector changed. This indicates a possible bug.");
    // MakeDataOwner on a Vector& would pass the checks above and make ~Vector delete[]
    // the stack buffer.
    MFEM_ASSERT(!OwnsData(),
                "StaticVector cannot own its data. This indicates a possible bug.");
  }

  using Vector::operator=;  // Extend the implicitly defined assignment operators
};

namespace linalg
{

// Returns the global vector size.
template <typename VecType>
inline HYPRE_BigInt GlobalSize(MPI_Comm comm, const VecType &x)
{
  HYPRE_BigInt N = x.Size();
  Mpi::GlobalSum(1, &N, comm);
  return N;
}

// Returns the global vector size for two vectors.
template <typename VecType1, typename VecType2>
inline std::pair<HYPRE_BigInt, HYPRE_BigInt> GlobalSize2(MPI_Comm comm, const VecType1 &x1,
                                                         const VecType2 &x2)
{
  HYPRE_BigInt N[2] = {x1.Size(), x2.Size()};
  Mpi::GlobalSum(2, N, comm);
  return {N[0], N[1]};
}

// Sets all entries of the vector corresponding to the given indices to the given (real)
// value or vector of values.
template <typename VecType>
void SetSubVector(VecType &x, const mfem::Array<int> &rows, double s);
template <typename VecType>
void SetSubVector(VecType &x, const mfem::Array<int> &rows, const VecType &y);

// Sets contiguous entries from start to the given vector.
template <typename VecType>
void SetSubVector(VecType &x, int start, const VecType &y);

// Sets all entries in the range [start, end) to  the given value.
template <typename VecType>
void SetSubVector(VecType &x, int start, int end, double s);

// Sets all entries of the vector to random numbers sampled from the [-1, 1] or [-1 - 1i,
// 1 + 1i] for complex-valued vectors.
template <typename VecType>
void SetRandom(MPI_Comm comm, VecType &x, int seed = 0);
template <typename VecType>
void SetRandomReal(MPI_Comm comm, VecType &x, int seed = 0);
template <typename VecType>
void SetRandomSign(MPI_Comm comm, VecType &x, int seed = 0);

// Calculate the local inner product yᴴ x or yᵀ x.
double LocalDot(const Vector &x, const Vector &y);
std::complex<double> LocalDot(const ComplexVector &x, const ComplexVector &y);

// Return the sums over i in [begin, end) of the M terms f(i), on the host. Each sum is
// split into several partial sums, which do not wait on each other's additions and are
// added in a fixed order.
template <int M, typename Function>
inline std::array<double, M> HostSums(int begin, int end, Function &&f)
{
  constexpr int K = 8;
  double s[M][K] = {};
  auto Add = [&](int i, int k)
  {
    const std::array<double, M> t = f(i);
    for (int m = 0; m < M; m++)
    {
      s[m][k] += t[m];
    }
  };
  int i = begin;
  for (; i + K <= end; i += K)
  {
    for (int k = 0; k < K; k++)
    {
      Add(i + k, k);
    }
  }
  for (int k = 0; i < end; i++, k++)
  {
    Add(i, k);
  }
  std::array<double, M> sum = {};
  for (int m = 0; m < M; m++)
  {
    for (int k = 0; k < K; k++)
    {
      sum[m] += s[m][k];
    }
  }
  return sum;
}

// Fused kernels for Gram-Schmidt orthogonalization against the basis V[0], ..., V[m - 1]:
// on the host, each call streams every basis vector once, by chunks, while the chunks of x
// and y stay in cache.

// Calculate the local inner products hx[j] = V[j]ᴴ x and, if y is given, hy[j] = V[j]ᴴ y
// for j < m. If extra is given, also extra[0] = xᴴ x and, with y, extra[1] = xᴴ y and
// extra[2] = yᴴ y.
void LocalMultiDot(const std::vector<Vector> &V, int m, const Vector &x, const Vector *y,
                   double *hx, double *hy, double *extra = nullptr);
void LocalMultiDot(const std::vector<ComplexVector> &V, int m, const ComplexVector &x,
                   const ComplexVector *y, std::complex<double> *hx,
                   std::complex<double> *hy, std::complex<double> *extra = nullptr);

// Calculate x = sx (x - Σⱼ hx[j] V[j]) (only the scaling if hx is null) and, if y is given,
// y = sy (y - Σⱼ hy[j] V[j] - gy x) with the updated x. Returns the local squared norm of
// the updated y, or of the updated x without y.
double MultiSubtract(const std::vector<Vector> &V, int m, Vector &x, const double *hx,
                     double sx, Vector *y = nullptr, const double *hy = nullptr,
                     double gy = 0.0, double sy = 1.0);
double MultiSubtract(const std::vector<ComplexVector> &V, int m, ComplexVector &x,
                     const std::complex<double> *hx, double sx, ComplexVector *y = nullptr,
                     const std::complex<double> *hy = nullptr,
                     std::complex<double> gy = 0.0, double sy = 1.0);

// Calculate the parallel inner product yᴴ x or yᵀ x.
template <typename VecType>
inline auto Dot(MPI_Comm comm, const VecType &x, const VecType &y)
{
  auto dot = LocalDot(x, y);
  Mpi::GlobalSum(1, &dot, comm);
  return dot;
}

// Calculate the vector 2-norm.
template <typename VecType>
inline auto Norml2(MPI_Comm comm, const VecType &x)
{
  return std::sqrt(std::abs(Dot(comm, x, x)));
}

// Normalize the vector, possibly with respect to an SPD matrix B.
template <typename VecType>
inline auto Normalize(MPI_Comm comm, VecType &x)
{
  auto norm = Norml2(comm, x);
  MFEM_ASSERT(norm > 0.0, "Zero vector norm in normalization!");
  x *= 1.0 / norm;
  return norm;
}

// Calculate the local sum of all elements in the vector.
double LocalSum(const Vector &x);
std::complex<double> LocalSum(const ComplexVector &x);

// Calculate the sum of all elements in the vector.
template <typename VecType>
inline auto Sum(MPI_Comm comm, const VecType &x)
{
  auto sum = LocalSum(x);
  Mpi::GlobalSum(1, &sum, comm);
  return sum;
}

// Calculate the mean of all elements in the vector.
template <typename VecType>
inline auto Mean(MPI_Comm comm, const VecType &x)
{
  using ScalarType = std::conditional_t<std::is_same_v<VecType, ComplexVector>,
                                        std::complex<double>, double>;
  ScalarType sum[2] = {LocalSum(x), ScalarType(x.Size())};
  Mpi::GlobalSum(2, sum, comm);
  return sum[0] / sum[1];
}

// Normalize a complex vector so its mean is on the positive real axis. A vector with
// exactly zero mean has no phase and is left unchanged, and one with a mean at rounding
// level gets an arbitrary phase. Returns the original mean phase.
inline double NormalizePhase(MPI_Comm comm, ComplexVector &x)
{
  std::complex<double> mean = Mean(comm, x);
  if (mean == 0.0)
  {
    return 0.0;
  }
  x *= std::conj(mean) / std::abs(mean);
  return std::atan2(mean.imag(), mean.real());
}

// Addition y += alpha * x.
template <typename VecType, typename ScalarType>
void AXPY(ScalarType alpha, const VecType &x, VecType &y);

// Addition y = alpha * x + beta * y.
template <typename VecType, typename ScalarType>
void AXPBY(ScalarType alpha, const VecType &x, ScalarType beta, VecType &y);

// Addition z = alpha * x + beta * y + gamma * z.
template <typename VecType, typename ScalarType>
void AXPBYPCZ(ScalarType alpha, const VecType &x, ScalarType beta, const VecType &y,
              ScalarType gamma, VecType &z);

// Additions y += alpha * x and then x = z + beta * x, in one pass over the vectors (the
// updates of the solution and the search direction in the conjugate gradient method).
template <typename VecType, typename ScalarType>
void AXPYAndAYPX(ScalarType alpha, VecType &x, VecType &y, ScalarType beta,
                 const VecType &z);

// Linear combinations Y[k] = s[k] (Y[k] + Σⱼ C[k + K j] X[j]) of the real vectors X, for
// K = 1, 2 or 4 real vectors Y, without Y[k] on the right if !add and with s[k] = 1 if s is
// null, in one pass over all vectors. An X[j] may also be one of the Y, for its value
// before the update. Zero coefficients skip their terms.
void LinearCombination(std::span<const Vector> X, const double *C,
                       std::span<Vector *const> Y, const double *s, bool add);

// Linear combination y = Σⱼ c[j] X[j] of the real vectors X with complex or real
// coefficients c, or y += Σⱼ c[j] X[j] if add.
void LinearCombination(std::span<const Vector> X, std::span<const std::complex<double>> c,
                       ComplexVector &y, bool add = false);
void LinearCombination(std::span<const Vector> X, std::span<const double> c, Vector &y,
                       bool add = false);

// Local inner products H[i + j m] = X[i] · Y[j] of the real vectors X (m of them) and
// Y, without the global reduction. On the host every vector is read once.
void LocalDots(std::span<const Vector> X, std::span<const Vector *const> Y, double *H);

// Compute element-wise square root, optionally with scaling (multiplied before the square
// root).
void Sqrt(Vector &x, double s = 1.0);

// 2D "cross product": returns the scalar A[0]*B[1] - A[1]*B[0].
template <typename VecTypeA, typename VecTypeB>
auto Cross2(const VecTypeA &A, const VecTypeB &B) -> decltype(A[0] * B[1])
{
  return A[0] * B[1] - A[1] * B[0];
}

// Compute the 3D Cartesian product between A and B and store the result in C.
// If add is true, accumulate the result to C instead of overwriting its
// content.
template <typename VecTypeA, typename VecTypeB, typename VecTypeC>
void Cross3(const VecTypeA &A, const VecTypeB &B, VecTypeC &C, bool add = false)
{
  if (add)
  {
    C[0] += A[1] * B[2] - A[2] * B[1];
    C[1] += A[2] * B[0] - A[0] * B[2];
    C[2] += A[0] * B[1] - A[1] * B[0];
  }
  else
  {
    C[0] = A[1] * B[2] - A[2] * B[1];
    C[1] = A[2] * B[0] - A[0] * B[2];
    C[2] = A[0] * B[1] - A[1] * B[0];
  }
}

}  // namespace linalg

}  // namespace palace

#endif  // PALACE_LINALG_VECTOR_HPP
