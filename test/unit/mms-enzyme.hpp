// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_TEST_MMS_ENZYME_HPP
#define PALACE_TEST_MMS_ENZYME_HPP

#include <array>
#include <type_traits>

#include <mfem.hpp>

template <typename ReturnType, typename... Args>
ReturnType __enzyme_autodiff(Args...);

template <typename ReturnType, typename... Args>
ReturnType __enzyme_fwddiff(Args...);

extern int enzyme_dup;
extern int enzyme_dupnoneed;
extern int enzyme_const;

namespace palace::testing
{

inline constexpr int kMmsDimension = 3;
using MmsCoordinates = std::array<double, kMmsDimension>;
// The Jacobian of a vector field, J[i][j] = ∂F_i/∂x_j. The Hessian of a scalar is the
// Jacobian of its gradient, so it has this type too.
using MmsJacobian = std::array<MmsCoordinates, kMmsDimension>;

namespace internal
{

inline MmsCoordinates ToCoordinates(const mfem::Vector &x)
{
  MFEM_VERIFY(x.Size() == kMmsDimension, "Expected three-dimensional MMS coordinates");
  MmsCoordinates coordinates{};
  for (int i = 0; i < kMmsDimension; i++)
  {
    coordinates[i] = x[i];
  }
  return coordinates;
}

template <auto Potential>
void EvaluatePotential(const MmsCoordinates &x, double &value)
{
  value = Potential(x);
}

template <auto Potential>
void EvaluateGradient(const MmsCoordinates &x, MmsCoordinates &gradient)
{
  gradient.fill(0.0);
  double value = 0.0;
  double seed = 1.0;
  __enzyme_autodiff<void>(EvaluatePotential<Potential>, enzyme_dup, &x, &gradient,
                          enzyme_dupnoneed, &value, &seed);
}

// Jacobian J_ij = ∂F_i/∂x_j of F(x, value) by one forward-mode pass per coordinate
// direction (J e_j is column j). F may itself contain an Enzyme derivative, which makes
// the pass forward-over-reverse (the Hessian of a scalar) or forward-over-forward (the
// Jacobian of a curl).
template <auto F>
MmsJacobian ForwardJacobian(const MmsCoordinates &x)
{
  MmsJacobian jacobian{};
  for (int j = 0; j < kMmsDimension; j++)
  {
    MmsCoordinates direction{};
    direction[j] = 1.0;
    MmsCoordinates value{};
    MmsCoordinates column{};
    __enzyme_fwddiff<void>(F, enzyme_dup, &x, &direction, enzyme_dupnoneed, &value,
                           &column);
    for (int i = 0; i < kMmsDimension; i++)
    {
      jacobian[i][j] = column[i];
    }
  }
  return jacobian;
}

template <auto Field>
void EvaluateField(const MmsCoordinates &x, MmsCoordinates &value)
{
  value = Field(x);
}

// ∇×F = (∂F_z/∂y − ∂F_y/∂z, ∂F_x/∂z − ∂F_z/∂x, ∂F_y/∂x − ∂F_x/∂y) from the Jacobian.
inline MmsCoordinates CurlFromJacobian(const MmsJacobian &J)
{
  return {J[2][1] - J[1][2], J[0][2] - J[2][0], J[1][0] - J[0][1]};
}

template <auto Field>
void EvaluateCurl(const MmsCoordinates &x, MmsCoordinates &curl)
{
  curl = CurlFromJacobian(ForwardJacobian<&EvaluateField<Field>>(x));
}

inline void ToVector(const MmsCoordinates &value, mfem::Vector &vector)
{
  for (int i = 0; i < kMmsDimension; i++)
  {
    vector[i] = value[i];
  }
}

}  // namespace internal

// Test-only manufactured scalar field generated from a user-supplied potential. Enzyme
// differentiates fixed-size coordinate storage; MFEM vectors are adapted at the boundary.
template <auto Potential>
class EnzymeMmsScalar
{
  static_assert(std::is_invocable_r_v<double, decltype(Potential), const MmsCoordinates &>,
                "The manufactured potential must be double(const MmsCoordinates &)");

public:
  explicit EnzymeMmsScalar(const MmsCoordinates &epsilon) : epsilon(epsilon) {}

  const MmsCoordinates &Permittivity() const { return epsilon; }

  double Value(const mfem::Vector &x) const
  {
    return Potential(internal::ToCoordinates(x));
  }

  MmsCoordinates Gradient(const mfem::Vector &x) const
  {
    MmsCoordinates gradient{};
    internal::EvaluateGradient<Potential>(internal::ToCoordinates(x), gradient);
    return gradient;
  }

  MmsJacobian Hessian(const mfem::Vector &x) const
  {
    return internal::ForwardJacobian<&internal::EvaluateGradient<Potential>>(
        internal::ToCoordinates(x));
  }

  void ElectricField(const mfem::Vector &x, mfem::Vector &electric) const
  {
    const auto gradient = Gradient(x);
    for (int i = 0; i < kMmsDimension; i++)
    {
      electric[i] = -gradient[i];
    }
  }

  double ChargeDensity(const mfem::Vector &x) const
  {
    const auto hessian = Hessian(x);
    double rho = 0.0;
    for (int i = 0; i < kMmsDimension; i++)
    {
      rho -= epsilon[i] * hessian[i][i];
    }
    return rho;
  }

  double NormalFlux(const mfem::Vector &x, const MmsCoordinates &normal) const
  {
    const auto gradient = Gradient(x);
    double flux = 0.0;
    for (int i = 0; i < kMmsDimension; i++)
    {
      flux += normal[i] * epsilon[i] * gradient[i];
    }
    return flux;
  }

private:
  MmsCoordinates epsilon;
};

// Test-only manufactured vector field F generated from a user-supplied expression: the
// electric field E of the driven tests, or the vector potential A of the magnetostatic
// one. The Jacobian J_ij = ∂F_i/∂x_j comes from one forward-mode pass per coordinate
// direction, and ∇×F is read off its antisymmetric part. The strong-form curl-curl term
// ∇×(μ⁻¹∇×F) differentiates ∇×F once more, as a whole, rather than assembling it from the
// 27 second derivatives ∂²F_i/∂x_j∂x_k.
template <auto Field>
struct EnzymeMmsVector
{
  static_assert(
      std::is_invocable_r_v<MmsCoordinates, decltype(Field), const MmsCoordinates &>,
      "The manufactured vector field must be MmsCoordinates(const MmsCoordinates &)");

  static void Value(const mfem::Vector &x, mfem::Vector &value)
  {
    internal::ToVector(Field(internal::ToCoordinates(x)), value);
  }

  // ∇×F.
  static void Curl(const mfem::Vector &x, mfem::Vector &curl)
  {
    MmsCoordinates value{};
    internal::EvaluateCurl<Field>(internal::ToCoordinates(x), value);
    internal::ToVector(value, curl);
  }

  // ∇×(μ⁻¹∇×F) for a constant diagonal μ. With G the Jacobian of ∇×F (forward-over-forward)
  // and H = μ⁻¹∇×F, a constant μ⁻¹ commutes with the derivative: ∂H_i/∂x_j = G_ij/μ_i.
  // The curl of H is then read off as in CurlFromJacobian. (A full constant tensor would
  // multiply G by μ⁻¹ from the left in the same way.)
  static void CurlOfScaledCurl(const mfem::Vector &x, const MmsCoordinates &mu,
                               mfem::Vector &curl_curl)
  {
    auto G = internal::ForwardJacobian<&internal::EvaluateCurl<Field>>(
        internal::ToCoordinates(x));
    for (int i = 0; i < kMmsDimension; i++)
    {
      for (int j = 0; j < kMmsDimension; j++)
      {
        G[i][j] /= mu[i];
      }
    }
    internal::ToVector(internal::CurlFromJacobian(G), curl_curl);
  }
};

}  // namespace palace::testing

#endif  // PALACE_TEST_MMS_ENZYME_HPP
