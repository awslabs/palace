// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "farfieldboundaryoperator.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <string>
#include "linalg/densematrix.hpp"
#include "models/boundaryattributes.hpp"
#include "models/materialoperator.hpp"
#include "utils/communication.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"
#include "utils/prettyprint.hpp"

namespace palace
{

FarfieldBoundaryOperator::FarfieldBoundaryOperator(const IoData &iodata,
                                                   const MaterialOperator &mat_op,
                                                   const mfem::ParMesh &mesh)
  : FarfieldBoundaryOperator(iodata.boundaries.farfield, iodata.problem.type, mat_op, mesh)
{
  CheckFloquetPassivity(iodata.solver, iodata.problem.type, iodata.units, mesh);
}

FarfieldBoundaryOperator::FarfieldBoundaryOperator(
    const config::FarfieldBoundaryData &farfield, ProblemType problem_type,
    const MaterialOperator &mat_op, const mfem::ParMesh &mesh)
  : mat_op(mat_op), farfield_attr(SetUpBoundaryProperties(farfield, problem_type, mesh))
{
  {
    auto split = mat_op.SplitCeedBdrAttributesByWaveAxes(farfield_attr);
    ceed_attr_other = std::move(split.other);
    for (const auto &[m, attrs] : split.materials)
    {
      for (std::size_t a = 0; a < mat_op.GetWaveAxes(m).size(); a++)
      {
        ceed_attr_dispersive.push_back({m, a, attrs});
      }
    }
    const auto constant = std::ranges::stable_partition(
        ceed_attr_dispersive, [&mat_op](const auto &d)
        { return mat_op.HasFrequencyDependentWaveScale(d.material, d.axes); });
    num_dispersive_damping = ceed_attr_dispersive.size() - constant.size();
  }
  // Print out BC info for all farfield attributes.
  if (farfield_attr.Size())
  {
    Mpi::Print("\nConfiguring Robin absorbing BC (order {:d}) at attributes:\n", order);
    std::ranges::sort(farfield_attr);
    utils::PrettyPrint(farfield_attr);
  }
  SetUpCurlCurlCoefficients();
}

mfem::Array<int> FarfieldBoundaryOperator::SetUpBoundaryProperties(
    const config::FarfieldBoundaryData &farfield, ProblemType problem_type,
    const mfem::ParMesh &mesh)
{
  // Check that impedance boundary attributes have been specified correctly.
  MeshBoundaryAttributes mesh_attrs(mesh);
  if (!farfield.empty())
  {
    CheckBoundaryAttributes(mesh_attrs, std::array{farfield}, "absorbing", false);
  }

  // Set the order of the farfield boundary condition.
  order = farfield.order;

  // Mark selected boundary attributes from the mesh as farfield.
  mfem::Array<int> farfield_bcs;
  farfield_bcs.Reserve(static_cast<int>(farfield.attributes.size()));
  for (auto attr : farfield.attributes)
  {
    if (!mesh_attrs.Contains(attr))
    {
      continue;  // Can just ignore if wrong
    }
    farfield_bcs.Append(attr);
  }
  MFEM_VERIFY(farfield_bcs.Size() == 0 || order < 2 ||
                  problem_type == ProblemType::DRIVEN ||
                  problem_type == ProblemType::EIGENMODE ||
                  problem_type == ProblemType::BOUNDARYMODE,
              "Second-order farfield boundaries are only available for frequency "
              "domain simulations!");
  return farfield_bcs;
}

void FarfieldBoundaryOperator::AddDampingBdrCoefficients(
    std::complex<double> coeff, MaterialPropertyCoefficient &fbr,
    MaterialPropertyCoefficient &fbi) const
{
  // First-order absorbing boundary condition.
  if (farfield_attr.Size() == 0)
  {
    return;
  }
  MaterialPropertyCoefficient invz0_func(mat_op.GetBdrAttributeToMaterial(),
                                         mat_op.GetInvImpedance());
  invz0_func.RestrictCoefficient(ceed_attr_other);
  fbr.AddCoefficient(invz0_func.GetAttributeToMaterial(),
                     invz0_func.GetMaterialProperties(), coeff.real());
  fbi.AddCoefficient(invz0_func.GetAttributeToMaterial(),
                     invz0_func.GetMaterialProperties(), coeff.imag());
  for (std::size_t k = num_dispersive_damping; k < ceed_attr_dispersive.size(); k++)
  {
    const auto scale = coeff * GetDispersiveScale(k, 1.0);  // The same at every frequency
    AddDispersiveDampingBdrCoefficients(k, scale.real(), fbr);
    AddDispersiveDampingBdrCoefficients(k, scale.imag(), fbi);
  }
}

void FarfieldBoundaryOperator::AddScalarDampingBdrCoefficients(
    std::complex<double> coeff, MaterialPropertyCoefficient &fbr,
    MaterialPropertyCoefficient &fbi) const
{
  if (farfield_attr.Size() == 0)
  {
    return;
  }
  // Scalar inverse impedance of the domain material adjacent to each farfield boundary
  // element, like for the in-plane term. The boundary attribute to material map is indexed
  // by libCEED boundary attribute: a mesh boundary attribute maps to one of these per
  // neighboring domain attribute.
  const auto &inv_z = mat_op.GetInvImpedance();
  const auto bdr_attr_to_mat = mat_op.GetBdrAttributeToMaterial();
  for (auto ceed_attr : ceed_attr_other)
  {
    const int mat_idx = bdr_attr_to_mat[ceed_attr - 1];
    MFEM_ASSERT(mat_idx >= 0, "Missing material for farfield boundary attribute!");
    fbr.AddMaterialProperty(ceed_attr, inv_z(0, 0, mat_idx), coeff.real());
    fbi.AddMaterialProperty(ceed_attr, inv_z(0, 0, mat_idx), coeff.imag());
  }
  for (std::size_t k = num_dispersive_damping; k < ceed_attr_dispersive.size(); k++)
  {
    const auto scale = coeff * GetDispersiveScale(k, 1.0);  // The same at every frequency
    AddDispersiveScalarDampingBdrCoefficients(k, scale.real(), fbr);
    AddDispersiveScalarDampingBdrCoefficients(k, scale.imag(), fbi);
  }
}

namespace
{

// Coefficient μ⁻¹c₀ of the second-order absorbing BC on the given boundary attributes.
MaterialPropertyCoefficient GetCurlCurlCoefficient(const MaterialOperator &mat_op,
                                                   const mfem::Array<int> &attr_list)
{
  mfem::DenseTensor muinvc0 =
      linalg::Mult(mat_op.GetInvPermeability(), mat_op.GetLightSpeed());
  MaterialPropertyCoefficient muinvc0_func(mat_op.GetBdrAttributeToMaterial(), muinvc0);
  muinvc0_func.RestrictCoefficient(mat_op.GetCeedBdrAttributes(attr_list));

  // Instead getting the correct normal of farfield boundary elements, just pick the
  // the first element normal. This is fine as long as the farfield material properties
  // are not anisotropic.
  mfem::Vector normal(mat_op.SpaceDimension());
  normal = 0.0;
  normal(0) = 1.0;
  muinvc0_func.NormalProjectedCoefficient(normal);
  return muinvc0_func;
}

// Material properties c M, for the scalar material properties c and the matrix M.
mfem::DenseTensor ScaledMaterialProperties(const mfem::DenseTensor &c,
                                           const mfem::DenseMatrix &M)
{
  MFEM_ASSERT(c.SizeI() == 1 && c.SizeJ() == 1,
              "Expected scalar material properties for the absorbing boundary!");
  mfem::DenseTensor mat_coeff(M.Height(), M.Width(), c.SizeK());
  for (int k = 0; k < c.SizeK(); k++)
  {
    mat_coeff(k).Set(c(0, 0, k), M);
  }
  return mat_coeff;
}

}  // namespace

void FarfieldBoundaryOperator::SetUpCurlCurlCoefficients()
{
  if (!farfield_attr.Size() || order < 2)
  {
    return;
  }
  const auto muinvc0_func = GetCurlCurlCoefficient(mat_op, farfield_attr);
  curlcurl_attr_mat = muinvc0_func.GetAttributeToMaterial();
  curlcurl_mat = muinvc0_func.GetMaterialProperties();

  // Matrices k kᵀ and [k x] of the Floquet wave vector k (k₀ with frequency scaling), for
  // the rotated boundary mass and mixed boundary curl terms. The cross product matrix is
  // the one of the domain Floquet terms.
  if (!mat_op.HasWaveVector())
  {
    return;
  }
  const auto &k = mat_op.GetWaveVector();
  MFEM_VERIFY(k.Size() == 3, "Floquet periodicity is only available in 3D!");
  mfem::DenseMatrix kkT(3);
  mfem::MultVVt(k, kkT);
  curlcurl_kkT_mat = ScaledMaterialProperties(curlcurl_mat, kkT);
  curlcurl_kx_mat = ScaledMaterialProperties(curlcurl_mat, mat_op.GetWaveVectorCross());
}

void FarfieldBoundaryOperator::CheckFloquetPassivity(const config::SolverData &solver,
                                                     ProblemType problem_type,
                                                     const Units &units,
                                                     const mfem::ParMesh &mesh) const
{
  if (!farfield_attr.Size() || order < 2 || !mat_op.HasWaveVector() ||
      mesh.SpaceDimension() != 3)
  {
    return;
  }

  // Lowest angular frequency of the simulation, where the wavenumber k is smallest.
  double omega_min = 0.0;
  if (problem_type == ProblemType::DRIVEN && !solver.driven.sample_f.empty())
  {
    omega_min = *std::ranges::min_element(solver.driven.sample_f);
  }
  else if (problem_type == ProblemType::EIGENMODE)
  {
    omega_min = solver.eigenmode.target;
  }
  const bool scaling = mat_op.HasFloquetFrequencyScaling();
  if (!scaling && omega_min <= 0.0)
  {
    return;
  }

  // Largest tangential part of the wave vector on the absorbing boundary elements, and
  // largest light speed of the materials next to them (with frequency scaling, the wave
  // vector is k₀ = k / ω).
  const auto &k = mat_op.GetWaveVector();
  const auto marker = mesh::AttrToMarker(mesh.bdr_attributes.Max(), farfield_attr);
  mfem::IsoparametricTransformation T;
  mfem::Vector normal(3);
  double kt_c_max[2] = {0.0, 0.0};  // |k_t|, c
  for (int i = 0; i < mesh.GetNBE(); i++)
  {
    if (!marker[mesh.GetBdrAttribute(i) - 1])
    {
      continue;
    }
    mesh.GetBdrElementTransformation(i, &T);
    T.SetIntPoint(&mfem::Geometries.GetCenter(T.GetGeometryType()));
    mfem::CalcOrtho(T.Jacobian(), normal);
    const double k_n = (k * normal) / normal.Norml2();
    kt_c_max[0] = std::max(kt_c_max[0], std::sqrt(std::max(k * k - k_n * k_n, 0.0)));
  }
  const auto bdr_attr_mat = mat_op.GetBdrAttributeToMaterial();
  for (auto attr : mat_op.GetCeedBdrAttributes(farfield_attr))
  {
    if (const int mat = bdr_attr_mat[attr - 1]; mat >= 0)
    {
      kt_c_max[1] = std::max(kt_c_max[1], mat_op.GetLightSpeedMax()[mat]);
    }
  }
  Mpi::GlobalMax(2, kt_c_max, mesh.GetComm());

  // k_t / k, with k = ω / c.
  const double ratio = kt_c_max[0] * kt_c_max[1] / (scaling ? 1.0 : omega_min);
  if (ratio > std::sqrt(2.0))
  {
    const std::string where =
        scaling ? std::string("at every frequency")
                : fmt::format("at {:.3e} GHz, the lowest frequency of the simulation",
                              units.Dimensionalize<Units::ValueType::FREQUENCY>(omega_min) /
                                  (2.0 * std::numbers::pi));
    Mpi::Warning(
        "The second-order absorbing boundary condition is not passive with this Floquet "
        "wave vector: its part tangential to the absorbing boundary is {:.3f} times the "
        "wavenumber k in the material at the boundary {}, above √2. For TE fields, the "
        "condition imposes the effective wavenumber k - k_t²/(2k), which is then "
        "negative, and the boundary injects energy (for example, into growing eigenmodes). "
        "The first-order absorbing boundary condition is passive.\n",
        ratio, where);
  }
}

void FarfieldBoundaryOperator::AddCurlCurlBdrCoefficients(
    std::complex<double> a, MaterialPropertyCoefficient &dfr,
    MaterialPropertyCoefficient &dfi, MaterialPropertyCoefficient &frr,
    MaterialPropertyCoefficient &fri, MaterialPropertyCoefficient *fpr,
    MaterialPropertyCoefficient *fpi) const
{
  AddCurlCurlBdrCoefficients(ceed_attr_other, a,
                             mat_op.HasFloquetFrequencyScaling() ? 0.0 : 1.0, dfr, dfi, frr,
                             fri, fpr, fpi);
}

void FarfieldBoundaryOperator::AddCurlCurlBdrCoefficients(
    const mfem::Array<int> &attrs, std::complex<double> a,
    std::complex<double> wave_vector_scale, MaterialPropertyCoefficient &dfr,
    MaterialPropertyCoefficient &dfi, MaterialPropertyCoefficient &frr,
    MaterialPropertyCoefficient &fri, MaterialPropertyCoefficient *fpr,
    MaterialPropertyCoefficient *fpi) const
{
  // β = 1/(2ik) = -i/(2k). The form C + T + i(X - Xᵀ) uses the surface curl of
  // E exp(-i k·x), as in docs/src/reference.md. Here k = wave_vector_scale k₀ for
  // frequency scaling, or k₀ otherwise. The sign of β is in a for system stamping,
  // and in a = -1 for M_ff, whose scalar is i·0.5/ω.
  if (attrs.Size() == 0 || order < 2)
  {
    return;
  }
  auto add =
      [&](MaterialPropertyCoefficient &f, const mfem::DenseTensor &tensor, double coeff)
  {
    if (coeff != 0.0)
    {
      MaterialPropertyCoefficient c(curlcurl_attr_mat, tensor);
      c.RestrictCoefficient(attrs);
      f.AddCoefficient(c.GetAttributeToMaterial(), c.GetMaterialProperties(), coeff);
    }
  };
  add(dfr, curlcurl_mat, a.real());
  add(dfi, curlcurl_mat, a.imag());
  if (!mat_op.HasWaveVector() || wave_vector_scale == 0.0)
  {
    return;
  }
  const auto rotated = a * wave_vector_scale * wave_vector_scale;
  const auto mixed = std::complex<double>(0.0, 1.0) * a * wave_vector_scale;
  add(frr, curlcurl_kkT_mat, rotated.real());
  add(fri, curlcurl_kkT_mat, rotated.imag());
  if (fpr)
  {
    add(*fpr, curlcurl_kx_mat, mixed.real());
  }
  if (fpi)
  {
    add(*fpi, curlcurl_kx_mat, mixed.imag());
  }
}

void FarfieldBoundaryOperator::AddExtraSystemBdrCoefficients(
    double omega, MaterialPropertyCoefficient &dfbr, MaterialPropertyCoefficient &dfbi,
    MaterialPropertyCoefficient &frbr, MaterialPropertyCoefficient &frbi,
    MaterialPropertyCoefficient *fpbr, MaterialPropertyCoefficient *fpbi)
{
  AddExtraSystemBdrCoefficients(std::complex<double>(omega, 0.0), dfbr, dfbi, frbr, frbi,
                                fpbr, fpbi);
}

void FarfieldBoundaryOperator::AddExtraSystemBdrCoefficients(
    std::complex<double> omega, MaterialPropertyCoefficient &dfbr,
    MaterialPropertyCoefficient &dfbi, MaterialPropertyCoefficient &frbr,
    MaterialPropertyCoefficient &frbi, MaterialPropertyCoefficient *fpbr,
    MaterialPropertyCoefficient *fpbi)
{
  constexpr std::complex<double> i(0.0, 1.0);
  AddCurlCurlBdrCoefficients(0.5 / (i * omega), dfbr, dfbi, frbr, frbi, fpbr, fpbi);
  for (std::size_t k = 0; k < ceed_attr_dispersive.size(); k++)
  {
    // All three second-order terms carry 1/r. With k = ω k₀, none belongs to the
    // frequency-independent damping or stiffness matrix on these attributes. The
    // first-order term is a frequency-dependent boundary mass term of SurfaceTerms, or a
    // damping term.
    const auto a =
        0.5 * GetDispersiveLightSpeedWeight(k) / (i * omega * GetDispersiveScale(k, omega));
    AddCurlCurlBdrCoefficients(ceed_attr_dispersive[k].attrs, a,
                               mat_op.HasFloquetFrequencyScaling() ? omega : 1.0, dfbr,
                               dfbi, frbr, frbi, fpbr, fpbi);
  }
}

void FarfieldBoundaryOperator::AddPreconditionerBdrCoefficients(
    std::complex<double> omega, MaterialPropertyCoefficient &df,
    MaterialPropertyCoefficient &fr) const
{
  // As in the upstream real-valued PC, make only the boundary curl-curl term
  // positive semidefinite and drop the antisymmetric mixed terms. The rotated
  // Floquet trace keeps its physical sign. Dispersive scalars use magnitudes. A first-order
  // term with a frequency-dependent scale is a frequency-dependent boundary mass term of
  // SurfaceTerms, which adds its preconditioner form.
  const auto a = 0.5 / (std::complex<double>(0.0, 1.0) * omega);
  MaterialPropertyCoefficient c(curlcurl_attr_mat, curlcurl_mat);
  if (order > 1 && ceed_attr_other.Size())
  {
    c.RestrictCoefficient(ceed_attr_other);
    df.AddCoefficient(c.GetAttributeToMaterial(), c.GetMaterialProperties(),
                      -(a.real() + a.imag()));
  }
  if (order > 1 && ceed_attr_other.Size() && mat_op.HasWaveVector() &&
      !mat_op.HasFloquetFrequencyScaling())
  {
    MaterialPropertyCoefficient t(curlcurl_attr_mat, curlcurl_kkT_mat);
    t.RestrictCoefficient(ceed_attr_other);
    fr.AddCoefficient(t.GetAttributeToMaterial(), t.GetMaterialProperties(),
                      a.real() + a.imag());
  }
  for (std::size_t k = 0; k < ceed_attr_dispersive.size(); k++)
  {
    const auto r = GetDispersiveScale(k, omega);
    AddDispersiveCurlCurlBdrCoefficients(k, std::abs(0.5 / (omega * r)), df);
    if (order > 1 && mat_op.HasWaveVector())
    {
      MaterialPropertyCoefficient t(curlcurl_attr_mat, curlcurl_kkT_mat);
      t.RestrictCoefficient(ceed_attr_dispersive[k].attrs);
      const auto scale = mat_op.HasFloquetFrequencyScaling() ? omega : 1.0;
      fr.AddCoefficient(t.GetAttributeToMaterial(), t.GetMaterialProperties(),
                        -GetDispersiveLightSpeedWeight(k) *
                            std::abs(0.5 * scale * scale / (omega * r)));
    }
  }
}

void FarfieldBoundaryOperator::AddFlippedPreconditionerBdrCoefficients(
    std::complex<double> omega, MaterialPropertyCoefficient &dfr,
    MaterialPropertyCoefficient &dfi) const
{
  // The flipped coefficients hold -a on the attributes of material k, a = 0.5/(iω r_k):
  // adding a and |a| leaves |a| on the imaginary part.
  for (std::size_t k = 0; k < ceed_attr_dispersive.size(); k++)
  {
    const auto a =
        0.5 / (std::complex<double>(0.0, 1.0) * omega * GetDispersiveScale(k, omega));
    AddDispersiveCurlCurlBdrCoefficients(k, a.real(), dfr);
    AddDispersiveCurlCurlBdrCoefficients(k, a.imag() + std::abs(a), dfi);
  }
}

std::complex<double>
FarfieldBoundaryOperator::GetDispersiveScale(std::size_t k,
                                             std::complex<double> omega) const
{
  const auto &d = ceed_attr_dispersive.at(k);
  return mat_op.EvaluateWaveScale(d.material, d.axes,
                                  std::complex<double>(0.0, 1.0) * omega);
}

std::complex<double> FarfieldBoundaryOperator::GetDispersiveScaleDerivative(
    std::size_t k, MaterialProperty property, std::complex<double> omega) const
{
  // r² = 1 - i tan δ + σ/(iωε).
  const auto &d = ceed_attr_dispersive.at(k);
  const auto &axes = mat_op.GetWaveAxes(d.material).at(d.axes);
  const std::complex<double> i(0.0, 1.0), r = GetDispersiveScale(k, omega);
  switch (property)
  {
    case MaterialProperty::PERMITTIVITY:
      return -0.5 * axes.sigma_eps / (i * omega * r * r);
    case MaterialProperty::LOSS_TANGENT:
      return -0.5 * i * axes.tandelta / (r * r);
    case MaterialProperty::CONDUCTIVITY:
      return 0.5 * axes.sigma_eps / (i * omega * r * r);
    case MaterialProperty::PERMEABILITY:
    case MaterialProperty::LONDON_DEPTH:
      break;
  }
  return 0.0;
}

std::complex<double>
FarfieldBoundaryOperator::DampingPoles::Evaluate(std::complex<double> s) const
{
  std::complex<double> value = damping * s;
  for (std::size_t j = 0; j < poles.size(); j++)
  {
    value += coeffs[j] * s / (s - poles[j]);
  }
  return value;
}

std::optional<FarfieldBoundaryOperator::DampingPoles>
FarfieldBoundaryOperator::GetDispersiveDampingPoles(std::size_t k, double omega_min,
                                                    double omega_max, double tol) const
{
  // For a conductivity, r = √(1 + z) with z = q/s, q = σ/ε. The Padé approximant of
  // √(1 + w) at w = 0 is 1 + Σⱼ aⱼ w/(1 + bⱼ w), with aⱼ = 2/(2n+1) sin²(jπ/(2n+1)) and
  // bⱼ = cos²(jπ/(2n+1)). It is used about the magnitude z₀ of z in the middle of the
  // range, 1 + z = (1 + z₀)(1 + w), where it converges for any q: the poles in s are on the
  // branch cut of r, -q < s < 0. Its error increases towards the branch cut and away from
  // the middle of the range, so that it is the largest at the ends of the range with the
  // lowest quality factor Q, where s is at an angle asin(1/(2Q)) from the imaginary axis.
  const double omega_0 = std::sqrt(omega_min * omega_max);
  const auto r_0 = GetDispersiveScale(k, omega_0);
  const double z_0 = -std::imag(r_0 * r_0), q = z_0 * omega_0;
  if (mat_op.HasFrequencyDependentPermittivityA2(ceed_attr_dispersive.at(k).material) ||
      z_0 <= 0.0)
  {
    return std::nullopt;
  }
  constexpr int max_poles = 40;
  for (int n = 1; n <= max_poles; n++)
  {
    DampingPoles approx;
    double sum = 0.0;
    for (int j = 1; j <= n; j++)
    {
      const double theta = j * std::numbers::pi / (2 * n + 1);
      const double a = 2.0 / (2 * n + 1) * std::pow(std::sin(theta), 2),
                   b = std::pow(std::cos(theta), 2), c = 1.0 + z_0 * (1.0 - b);
      approx.poles.push_back(-b * q / c);
      approx.coeffs.push_back(std::pow(1.0 + z_0, 1.5) * a * q / (c * c));
      sum += a / c;
    }
    approx.damping = std::sqrt(1.0 + z_0) * (1.0 - z_0 * sum);
    double error = 0.0;
    for (double omega_abs : {omega_min, omega_max})
    {
      const auto omega = std::polar(omega_abs, std::numbers::pi / 6.0);  // Q = 1
      const auto s = std::complex<double>(0.0, 1.0) * omega;
      error = std::max(
          error, std::abs(approx.Evaluate(s) / (s * GetDispersiveScale(k, omega)) - 1.0));
    }
    if (error <= tol)
    {
      return approx;
    }
  }
  return std::nullopt;
}

mfem::DenseMatrix FarfieldBoundaryOperator::GetDispersiveInvImpedance(std::size_t k) const
{
  // The inverse impedance and the projector commute, except where a cross-section is
  // oblique to the principal axes of an anisotropic material.
  const auto &d = ceed_attr_dispersive.at(k);
  const int mat_idx = mat_op.GetBdrAttributeToMaterial()[d.attrs[0] - 1];
  const auto &projector = mat_op.GetWaveAxes(d.material).at(d.axes).projector;
  mfem::DenseMatrix inv_z(projector.Height());
  mfem::Mult(mat_op.GetInvImpedance()(mat_idx), projector, inv_z);
  inv_z.Symmetrize();
  return inv_z;
}

double FarfieldBoundaryOperator::GetDispersiveLightSpeedWeight(std::size_t k) const
{
  const auto &d = ceed_attr_dispersive.at(k);
  return mat_op.GetWaveAxes(d.material).at(d.axes).light_speed_weight;
}

void FarfieldBoundaryOperator::AddDispersiveDampingBdrCoefficients(
    std::size_t k, double coeff, MaterialPropertyCoefficient &fb) const
{
  const auto &attrs = ceed_attr_dispersive.at(k).attrs;
  if (coeff != 0.0 && attrs.Size())
  {
    fb.AddMaterialProperty(attrs, GetDispersiveInvImpedance(k), coeff);
  }
}

void FarfieldBoundaryOperator::AddCurlCurlBdrCoefficients(
    double coeff, MaterialPropertyCoefficient &df) const
{
  if (coeff != 0.0 && order > 1 && ceed_attr_other.Size())
  {
    MaterialPropertyCoefficient c(curlcurl_attr_mat, curlcurl_mat);
    c.RestrictCoefficient(ceed_attr_other);
    df.AddCoefficient(c.GetAttributeToMaterial(), c.GetMaterialProperties(), coeff);
  }
}

void FarfieldBoundaryOperator::AddDispersiveCurlCurlBdrCoefficients(
    std::size_t k, double coeff, MaterialPropertyCoefficient &df) const
{
  const auto &attrs = ceed_attr_dispersive.at(k).attrs;
  if (coeff != 0.0 && order > 1 && attrs.Size())
  {
    MaterialPropertyCoefficient c(curlcurl_attr_mat, curlcurl_mat);
    c.RestrictCoefficient(attrs);
    df.AddCoefficient(c.GetAttributeToMaterial(), c.GetMaterialProperties(),
                      coeff * GetDispersiveLightSpeedWeight(k));
  }
}

void FarfieldBoundaryOperator::AddDispersiveCurlCurlBdrCoefficients(
    std::size_t k, std::complex<double> a, MaterialPropertyCoefficient &dfr,
    MaterialPropertyCoefficient &dfi, MaterialPropertyCoefficient &frr,
    MaterialPropertyCoefficient &fri, MaterialPropertyCoefficient *fpr,
    MaterialPropertyCoefficient *fpi) const
{
  AddCurlCurlBdrCoefficients(
      ceed_attr_dispersive.at(k).attrs, a * GetDispersiveLightSpeedWeight(k),
      mat_op.HasFloquetFrequencyScaling() ? 0.0 : 1.0, dfr, dfi, frr, fri, fpr, fpi);
}

void FarfieldBoundaryOperator::AddDispersiveScalarDampingBdrCoefficients(
    std::size_t k, double coeff, MaterialPropertyCoefficient &fb) const
{
  const auto &attrs = ceed_attr_dispersive.at(k).attrs;
  if (attrs.Size())
  {
    fb.AddMaterialProperty(attrs, GetDispersiveInvImpedance(k)(0, 0), coeff);
  }
}

void FarfieldBoundaryOperator::AddDispersiveDampingFloquetBdrCoefficients(
    std::size_t k, double coeff, MaterialPropertyCoefficient &fr) const
{
  if (order < 2 || !mat_op.HasWaveVector() || !mat_op.HasFloquetFrequencyScaling())
  {
    return;
  }
  MaterialPropertyCoefficient t(curlcurl_attr_mat, curlcurl_kkT_mat);
  t.RestrictCoefficient(ceed_attr_dispersive.at(k).attrs);
  fr.AddCoefficient(t.GetAttributeToMaterial(), t.GetMaterialProperties(),
                    -0.5 * coeff * GetDispersiveLightSpeedWeight(k));
}

void FarfieldBoundaryOperator::AddDispersiveStiffnessFloquetBdrCoefficients(
    std::size_t k, double coeff, MaterialPropertyCoefficient &fp) const
{
  if (order < 2 || !mat_op.HasWaveVector() || !mat_op.HasFloquetFrequencyScaling())
  {
    return;
  }
  MaterialPropertyCoefficient x(curlcurl_attr_mat, curlcurl_kx_mat);
  x.RestrictCoefficient(ceed_attr_dispersive.at(k).attrs);
  fp.AddCoefficient(x.GetAttributeToMaterial(), x.GetMaterialProperties(),
                    0.5 * coeff * GetDispersiveLightSpeedWeight(k));
}

void FarfieldBoundaryOperator::AddDampingFloquetBdrCoefficients(
    double coeff, MaterialPropertyCoefficient &frb)
{
  // The rotated trace scales as iω when k = ω k₀, on nondispersive attributes only.
  if (!farfield_attr.Size() || order < 2 || !mat_op.HasWaveVector() ||
      !mat_op.HasFloquetFrequencyScaling())
  {
    return;
  }
  MaterialPropertyCoefficient t(curlcurl_attr_mat, curlcurl_kkT_mat);
  t.RestrictCoefficient(ceed_attr_other);
  frb.AddCoefficient(t.GetAttributeToMaterial(), t.GetMaterialProperties(), -0.5 * coeff);
}

void FarfieldBoundaryOperator::AddStiffnessFloquetBdrCoefficients(
    double coeff, MaterialPropertyCoefficient &fpb)
{
  // The mixed boundary curl scales as 1 when k = ω k₀, on nondispersive attributes only.
  if (!farfield_attr.Size() || order < 2 || !mat_op.HasWaveVector() ||
      !mat_op.HasFloquetFrequencyScaling())
  {
    return;
  }
  MaterialPropertyCoefficient x(curlcurl_attr_mat, curlcurl_kx_mat);
  x.RestrictCoefficient(ceed_attr_other);
  fpb.AddCoefficient(x.GetAttributeToMaterial(), x.GetMaterialProperties(), 0.5 * coeff);
}

}  // namespace palace
