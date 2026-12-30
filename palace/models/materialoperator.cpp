// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "materialoperator.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <fmt/format.h>
#include <fmt/ranges.h>
#include "linalg/densematrix.hpp"
#include "utils/communication.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"
#include "utils/permittivitymodel.hpp"

namespace palace
{

namespace internal::mat
{

template <std::size_t N>
bool IsOrthonormal(const config::SymmetricMatrixData<N> &data)
{

  // All the vectors are normalized.
  constexpr auto tol = 1.0e-6;
  auto UnitNorm = [&](const std::array<double, N> &x)
  {
    double s = -1.0;
    for (const auto &i : x)
    {
      s += std::pow(i, 2);
    }
    return std::abs(s) < tol;
  };
  bool valid = std::ranges::all_of(data.v, UnitNorm);

  // All the vectors are orthogonal.
  for (std::size_t i1 = 0; i1 < N; i1++)
  {
    const auto &v1 = data.v.at(i1);
    for (std::size_t i2 = i1 + 1; i2 < N; i2++)
    {
      const auto &v2 = data.v.at(i2);
      double s = 0.0;
      for (std::size_t j = 0; j < N; j++)
      {
        s += v1[j] * v2[j];
      }
      valid &= std::abs(s) < tol;
    }
  }
  return valid;
}

template <std::size_t N>
bool IsValid(const config::SymmetricMatrixData<N> &data)
{
  return IsOrthonormal(data) &&
         std::ranges::all_of(data.s, [](auto d) { return std::abs(d) > 0.0; });
}

template <std::size_t N>
bool IsIsotropic(const config::SymmetricMatrixData<N> &data)
{
  return IsOrthonormal(data) &&
         std::ranges::all_of(data.s, [&](auto d) { return d == data.s[0]; });
}

template <std::size_t N>
bool IsIdentity(const config::SymmetricMatrixData<N> &data)
{
  return IsOrthonormal(data) &&
         std::ranges::all_of(data.s, [](auto d) { return d == 1.0; });
}

template <std::size_t N>
mfem::DenseMatrix ToDenseMatrix(const config::SymmetricMatrixData<N> &data)
{
  mfem::DenseMatrix M(N, N);
  mfem::Vector V(N);
  for (std::size_t i = 0; i < N; i++)
  {
    for (std::size_t j = 0; j < N; j++)
    {
      V(j) = data.v[i][j];
    }
    AddMult_a_VVt(data.s[i], V, M);
  }
  return M;
}

// Extract the leading sdim x sdim submatrix from a SymmetricMatrixData<N> matrix.
template <std::size_t N>
mfem::DenseMatrix ToDenseMatrixTruncated(const config::SymmetricMatrixData<N> &data,
                                         int sdim)
{
  auto M = ToDenseMatrix(data);
  if (sdim >= static_cast<int>(N))
  {
    return M;
  }
  mfem::DenseMatrix Msub(sdim, sdim);
  for (int i = 0; i < sdim; i++)
  {
    for (int j = 0; j < sdim; j++)
    {
      Msub(i, j) = M(i, j);
    }
  }
  return Msub;
}

}  // namespace internal::mat

namespace
{

// The wave axes of a material in a frequency domain problem (see MaterialOperator::
// WaveAxes): the principal axes of its loss tangent or of its σ/ε∞, of which only one is
// nonzero.
std::vector<MaterialOperator::WaveAxes> SetUpWaveAxes(const config::MaterialData &data,
                                                      int sdim)
{
  const auto eps = internal::mat::ToDenseMatrixTruncated(data.epsilon_r, sdim);
  const auto tandelta = internal::mat::ToDenseMatrixTruncated(data.tandelta, sdim);
  const auto sigma = internal::mat::ToDenseMatrixTruncated(data.sigma, sdim);
  const bool conductive = sigma.MaxMaxNorm() > 0.0;
  if (!conductive && tandelta.MaxMaxNorm() == 0.0 &&
      !data.HasFrequencyDependentPermittivity())
  {
    return {};
  }
  mfem::DenseMatrix loss(tandelta), temp(sdim);
  if (conductive)
  {
    // ε^(-1/2) σ ε^(-1/2), which is symmetric, also where a cross-section is oblique to the
    // principal axes and ε and σ do not commute in its plane.
    const auto eps_invsqrt = linalg::MatrixPow(eps, -0.5);
    Mult(eps_invsqrt, sigma, temp);
    Mult(temp, eps_invsqrt, loss);
    loss.Symmetrize();
  }
  // μ⁻¹ (μ ε)^(-1/2).
  mfem::DenseMatrix muinv_c0(sdim), muinv(sdim);
  const auto mu = internal::mat::ToDenseMatrixTruncated(data.mu_r, sdim);
  mfem::DenseMatrixInverse(mu, true).GetInverseMatrix(muinv);
  Mult(mu, eps, temp);
  Mult(muinv, linalg::MatrixPow(temp, -0.5), muinv_c0);

  std::vector<MaterialOperator::WaveAxes> axes;
  for (auto &[value, projector] : linalg::EigenspaceProjectors(loss))
  {
    Mult(muinv_c0, projector, temp);
    axes.push_back({conductive ? 0.0 : value, conductive ? value : 0.0,
                    std::move(projector), temp(0, 0) / muinv_c0(0, 0)});
  }
  return axes;
}

}  // namespace

MaterialOperator::MaterialOperator(const std::vector<config::MaterialData> &materials,
                                   const config::PeriodicBoundaryData &periodic,
                                   ProblemType problem_type, const Mesh &mesh,
                                   const std::vector<config::PMLData> &pml, int fe_order)
  : mesh(mesh)
{
  SetUpMaterialProperties(materials, periodic, problem_type, mesh);
  SetUpPML(pml, materials, problem_type, mesh, fe_order);
}

MaterialOperator::MaterialOperator(const IoData &iodata, const Mesh &mesh)
  : MaterialOperator(iodata.domains.materials, iodata.boundaries.periodic,
                     iodata.problem.type, mesh, iodata.domains.pml, iodata.solver.order)
{
}

void MaterialOperator::SetUpMaterialProperties(
    const std::vector<config::MaterialData> &materials,
    const config::PeriodicBoundaryData &periodic, ProblemType problem_type,
    const mfem::ParMesh &mesh)
{
  // Check material attributes and canonicalize globally indexed model data before the
  // rank-local material compaction below. In particular, do not key this state on attr_mat:
  // a material support can be absent from a rank's partition.
  MFEM_VERIFY(!materials.empty(), "Materials must be non-empty!");
  frequency_dependent_materials.assign(materials.size(), FrequencyDependentMaterial{});
  std::vector<double> permittivity_pole_conductivity(materials.size(), 0.0);
  for (std::size_t i = 0; i < materials.size(); i++)
  {
    const auto &data = materials[i];
    for (auto attr : data.attributes)
    {
      MFEM_VERIFY(attr > 0, "Material attribute tags must be positive!");
    }
    // Static problems see a frequency-dependent material at zero frequency: electrostatics
    // through its static permittivity below, and magnetostatics not at all.
    if (!data.HasFrequencyDependentPermittivity() ||
        problem_type == ProblemType::ELECTROSTATIC ||
        problem_type == ProblemType::MAGNETOSTATIC)
    {
      continue;
    }

    MFEM_VERIFY(internal::mat::IsIsotropic(data.epsilon_r),
                "Frequency-dependent material Permittivity must be scalar!");
    MFEM_VERIFY(std::all_of(data.tandelta.s.begin(), data.tandelta.s.end(),
                            [](double x) { return x == 0.0; }),
                "Frequency-dependent material Permittivity is incompatible with LossTan!");
    auto &fd = frequency_dependent_materials[i];
    fd.attributes = data.attributes;
    fd.eps_inf = data.epsilon_r.s[0];
    // The user conductivity (without the zero poles folded into mat_sigma below), for the
    // wave permittivity of the boundaries.
    fd.sigma_isotropic = internal::mat::IsIsotropic(data.sigma);
    fd.sigma = data.sigma.s[0];
    for (auto mu : data.mu_r.s)
    {
      fd.mu_max = std::max(fd.mu_max, std::abs(mu));
    }
    permittivity::CheckTerms(data.epsilon_r.s[0], data.permittivity_terms);
    fd.terms = data.permittivity_terms;
    for (const auto &term : permittivity::PoleTerms(data.permittivity_terms))
    {
      if (term.pole == std::complex<double>{0.0, 0.0})
      {
        // r s² / s = r s exactly, so a zero pole is ordinary conductivity in the
        // nondimensional Maxwell system and needs no nonlinear operator state.
        permittivity_pole_conductivity[i] += term.residue.real();
      }
      else
      {
        // Terms with a common pole (two Debye terms with the same relaxation time, or a
        // PoleResidue term at a Lorentz pole) are one pole term with the sum of their
        // residues, which CheckTerms requires to be nonzero: the linearized eigensolvers
        // take one auxiliary unknown for each distinct pole.
        auto AddPoleTerm = [&fd](std::complex<double> pole, std::complex<double> residue)
        {
          auto it = std::ranges::find(fd.pole_terms, pole, &PermittivityPoleTerm::pole);
          if (it != fd.pole_terms.end())
          {
            it->residue += residue;
          }
          else
          {
            fd.pole_terms.push_back({pole, residue});
          }
        };
        AddPoleTerm(term.pole, term.residue);
        if (term.pole.imag() > 0.0)
        {
          AddPoleTerm(std::conj(term.pole), std::conj(term.residue));
        }
      }
    }
    fd.nonrational_terms = permittivity::NonRationalTerms(data.permittivity_terms);
  }

  // Set up material properties of the different domain regions, represented with element-
  // wise constant matrix-valued coefficients for the relative permeability, permittivity,
  // and other material properties.
  const auto &loc_attr = this->mesh.GetCeedAttributes();
  mfem::Array<int> mat_marker(materials.size());
  mat_marker = 0;
  int nmats = 0;
  for (std::size_t i = 0; i < materials.size(); i++)
  {
    const auto &data = materials[i];
    for (auto attr : data.attributes)
    {
      if (loc_attr.contains(attr))
      {
        mat_marker[i] = 1;
        nmats++;
        break;
      }
    }
  }
  // A nonlinear material support must be represented identically on all ranks, even where
  // its local operator is empty.
  // The same holds for the configured model of any frequency-dependent material, including
  // one with only exact zero poles, which has no nonlinear term.
  const std::size_t nm = materials.size();
  std::unique_ptr<bool[]> model_support(new bool[3 * nm]);
  for (std::size_t i = 0; i < nm; i++)
  {
    const auto &fd = frequency_dependent_materials[i];
    model_support[i] =
        mat_marker[i] && (!fd.pole_terms.empty() || !fd.nonrational_terms.empty());
    model_support[nm + i] = mat_marker[i] && !fd.terms.empty();
    model_support[2 * nm + i] = mat_marker[i];
  }
  Mpi::GlobalOr(static_cast<int>(3 * nm), model_support.get(), mesh.GetComm());
  for (std::size_t i = 0; i < nm; i++)
  {
    frequency_dependent_materials[i].support = model_support[i];
    frequency_dependent_materials[i].model_support = model_support[nm + i];
  }
  // The frequency-dependent route is chosen by the models with mesh support on any process,
  // the same on every process, not by the configured materials: a model on no element of
  // the mesh (such as one away from a port cross-section) leaves the constant-material
  // paths unchanged.
  has_frequency_dependent_permittivity = std::ranges::any_of(
      frequency_dependent_materials, [](const auto &fd) { return fd.model_support; });

  attr_mat.SetSize(loc_attr.size());
  attr_mat = -1;

  attr_is_isotropic.SetSize(nmats);
  local_mat_to_material.SetSize(nmats);

  const int sdim = mesh.SpaceDimension();
  mat_muinv.SetSize(sdim, sdim, nmats);
  if (sdim == 2)
  {
    mat_muinv_scalar.SetSize(1, 1, nmats);
    mat_epsilon_scalar.SetSize(1, 1, nmats);
    mat_epsilon_imag_scalar.SetSize(1, 1, nmats);
    mat_epsilon_abs_scalar.SetSize(1, 1, nmats);
    mat_sigma_scalar.SetSize(1, 1, nmats);
    mat_invLondon_scalar.SetSize(1, 1, nmats);
  }
  mat_epsilon.SetSize(sdim, sdim, nmats);
  mat_epsilon_imag.SetSize(sdim, sdim, nmats);
  mat_epsilon_abs.SetSize(sdim, sdim, nmats);
  mat_invz0.SetSize(sdim, sdim, nmats);
  mat_c0.SetSize(sdim, sdim, nmats);
  mat_sigma.SetSize(sdim, sdim, nmats);
  mat_invLondon.SetSize(sdim, sdim, nmats);
  mat_c0_min.SetSize(nmats);
  mat_c0_max.SetSize(nmats);
  mat_mu_eps_max.SetSize(nmats);
  mat_muinvkx.SetSize(sdim, sdim, nmats);
  mat_kxTmuinvkx.SetSize(sdim, sdim, nmats);
  mat_kx.SetSize(sdim, sdim, nmats);
  has_losstan_attr = has_conductivity_attr = has_london_attr = has_wave_attr = false;

  // Set up Floquet wave vector for periodic meshes with phase-delay constraints.
  SetUpFloquetWaveVector(periodic, problem_type, mesh);

  int count = 0;
  for (std::size_t i = 0; i < materials.size(); i++)
  {
    if (!mat_marker[i])
    {
      continue;
    }
    local_mat_to_material[count] = static_cast<int>(i);
    // Electrostatics uses the static permittivity of a frequency-dependent material.
    config::MaterialData data = materials[i];
    if (problem_type == ProblemType::ELECTROSTATIC &&
        data.HasFrequencyDependentPermittivity())
    {
      const double eps = data.StaticPermittivity();
      data.epsilon_r.s = {eps, eps, eps};
    }
    double mu_max = 0.0, eps_max = 0.0;
    for (std::size_t d = 0; d < data.mu_r.s.size(); d++)
    {
      mu_max = std::max(mu_max, std::abs(data.mu_r.s[d]));
      eps_max = std::max(eps_max, std::abs(data.epsilon_r.s[d]));
    }
    mat_mu_eps_max[count] = mu_max * eps_max;

    if (problem_type == ProblemType::ELECTROSTATIC)
    {
      MFEM_VERIFY(internal::mat::IsValid(data.epsilon_r),
                  "Material has no valid permittivity defined!");
      MFEM_VERIFY(
          std::ranges::all_of(data.epsilon_r.s, [](double x) { return std::isfinite(x); }),
          "Electrostatic problem type requires a finite static material "
          "permittivity, which a pole at zero frequency (Drude) or a conductor term "
          "(MattisBardeen, TabulatedConductivity) does not have!");
      if (!internal::mat::IsIdentity(data.mu_r) || internal::mat::IsValid(data.sigma) ||
          std::abs(data.lambda_L) > 0.0)
      {
        Mpi::Warning(
            "Electrostatic problem type does not account for material permeability,\n"
            "electrical conductivity, or London depth!\n");
      }
    }
    else if (problem_type == ProblemType::MAGNETOSTATIC)
    {
      MFEM_VERIFY(internal::mat::IsValid(data.mu_r),
                  "Material has no valid permeability defined!");
      MFEM_VERIFY(
          std::ranges::all_of(data.mu_r.s, [](double x) { return std::isfinite(x); }),
          "Magnetostatic problem type requires a finite material permeability!");
      if (!internal::mat::IsIdentity(data.epsilon_r) ||
          data.HasFrequencyDependentPermittivity() ||
          internal::mat::IsValid(data.tandelta) || internal::mat::IsValid(data.sigma))
      {
        Mpi::Warning(
            "Magnetostatic problem type does not account for material permittivity,\n"
            "loss tangent, or electrical conductivity!\n");
      }
    }
    else
    {
      MFEM_VERIFY(internal::mat::IsValid(data.mu_r) &&
                      internal::mat::IsValid(data.epsilon_r),
                  "Material has no valid permeability or no valid permittivity defined!");
      if (problem_type == ProblemType::TRANSIENT)
      {
        MFEM_VERIFY(!internal::mat::IsValid(data.tandelta),
                    "Transient problem type does not support material loss tangent, use "
                    "electrical conductivity instead!");
      }
      else
      {
        MFEM_VERIFY(
            !(internal::mat::IsValid(data.tandelta) && internal::mat::IsValid(data.sigma)),
            "Material loss model should probably use only one of loss tangent or "
            "electrical conductivity!");
      }
    }

    attr_is_isotropic[count] = internal::mat::IsIsotropic(data.mu_r) &&
                               internal::mat::IsIsotropic(data.epsilon_r) &&
                               internal::mat::IsIsotropic(data.tandelta) &&
                               internal::mat::IsIsotropic(data.sigma);

    // Map all attributes to this material property index.
    for (auto attr : data.attributes)
    {
      auto it = loc_attr.find(attr);
      if (it != loc_attr.end())
      {
        MFEM_VERIFY(
            attr_mat[it->second - 1] < 0,
            "Detected multiple definitions of material properties for domain attribute "
                << attr << "!");
        attr_mat[it->second - 1] = count;
      }
    }

    // Compute the inverse of the input permeability matrix. Use truncated versions
    // of the config 3x3 matrices for 2D meshes.
    mfem::DenseMatrix mat_mu = internal::mat::ToDenseMatrixTruncated(data.mu_r, sdim);
    mfem::DenseMatrixInverse(mat_mu, true).GetInverseMatrix(mat_muinv(count));
    if (sdim == 2)
    {
      // In 2D, compute out-of-plane scalar components using n^T M_3x3 n projection.
      // For axis-aligned meshes n = [0, 0, 1], giving the (2, 2) entry; this remains
      // correct for non-axis-aligned cross-sections once the driver has pre-rotated
      // the config materials into the local frame via RotateMaterialDefinitions.
      const mfem::Vector normal({0.0, 0.0, 1.0});
      auto ProjectNormal = [&normal](const mfem::DenseMatrix &M3) -> double
      { return M3.InnerProduct(normal, normal); };

      mfem::DenseMatrix mat_mu_3d = internal::mat::ToDenseMatrix(data.mu_r);
      mfem::DenseMatrix mat_muinv_3d(3, 3);
      mfem::DenseMatrixInverse(mat_mu_3d, true).GetInverseMatrix(mat_muinv_3d);
      mat_muinv_scalar(count)(0, 0) = ProjectNormal(mat_muinv_3d);

      mfem::DenseMatrix mat_eps_3d = internal::mat::ToDenseMatrix(data.epsilon_r);
      mat_epsilon_scalar(count)(0, 0) = ProjectNormal(mat_eps_3d);

      mfem::DenseMatrix mat_td_3d = internal::mat::ToDenseMatrix(data.tandelta);
      mfem::DenseMatrix epstd_3d(3, 3);
      Mult(mat_eps_3d, mat_td_3d, epstd_3d);
      mat_epsilon_imag_scalar(count)(0, 0) = -ProjectNormal(epstd_3d);

      // ε * √(I + tan(δ) * tan(δ)ᵀ), as for the in-plane components below.
      mfem::DenseMatrix tdtdt_3d(3, 3), epsabs_3d(3, 3);
      MultAAt(mat_td_3d, tdtdt_3d);
      for (int d = 0; d < 3; d++)
      {
        tdtdt_3d(d, d) += 1.0;
      }
      Mult(mat_eps_3d, linalg::MatrixSqrt(tdtdt_3d), epsabs_3d);
      mat_epsilon_abs_scalar(count)(0, 0) = ProjectNormal(epsabs_3d);

      mfem::DenseMatrix mat_sigma_3d = internal::mat::ToDenseMatrix(data.sigma);
      for (int d = 0; d < mat_sigma_3d.Height(); d++)
      {
        mat_sigma_3d(d, d) += permittivity_pole_conductivity[i];
      }
      mat_sigma_scalar(count)(0, 0) = ProjectNormal(mat_sigma_3d);
    }

    // Material permittivity: Re{ε} = ε, Im{ε} = -ε * tan(δ)
    mfem::DenseMatrix T(sdim, sdim);
    mat_epsilon(count).Set(1.0,
                           internal::mat::ToDenseMatrixTruncated(data.epsilon_r, sdim));
    Mult(mat_epsilon(count), internal::mat::ToDenseMatrixTruncated(data.tandelta, sdim), T);
    T *= -1.0;
    mat_epsilon_imag(count).Set(1.0, T);
    if (mat_epsilon_imag(count).MaxMaxNorm() > 0.0)
    {
      has_losstan_attr = true;
    }

    // ε * √(I + tan(δ) * tan(δ)ᵀ)
    MultAAt(internal::mat::ToDenseMatrixTruncated(data.tandelta, sdim), T);
    for (int d = 0; d < T.Height(); d++)
    {
      T(d, d) += 1.0;
    }
    Mult(mat_epsilon(count), linalg::MatrixSqrt(T), mat_epsilon_abs(count));

    // √(μ⁻¹ ε)
    Mult(mat_muinv(count), mat_epsilon(count), mat_invz0(count));
    mat_invz0(count).Set(1.0, linalg::MatrixSqrt(mat_invz0(count)));

    // √((μ ε)⁻¹)
    Mult(mat_mu, mat_epsilon(count), T);
    mat_c0(count).Set(1.0, linalg::MatrixPow(T, -0.5));
    mat_c0_min[count] = linalg::SingularValueMin(mat_c0(count));
    mat_c0_max[count] = linalg::SingularValueMax(mat_c0(count));

    // Electrical conductivity, σ. Exact zero permittivity poles contribute an isotropic
    // r to this ordinary damping coefficient.
    mat_sigma(count).Set(1.0, internal::mat::ToDenseMatrixTruncated(data.sigma, sdim));
    for (int d = 0; d < sdim; d++)
    {
      mat_sigma(count)(d, d) += permittivity_pole_conductivity[i];
    }
    if (mat_sigma(count).MaxMaxNorm() > 0.0)
    {
      has_conductivity_attr = true;
    }

    // λ⁻² * μ⁻¹
    {
      double invL2 = std::abs(data.lambda_L) > 0.0 ? std::pow(data.lambda_L, -2.0) : 0.0;
      mat_invLondon(count).Set(1.0, mat_muinv(count));
      mat_invLondon(count) *= invL2;
      if (sdim == 2)
      {
        // Scalar out-of-plane London depth: λ⁻² * n^T μ⁻¹ n.
        mat_invLondon_scalar(count)(0, 0) = mat_muinv_scalar(count)(0, 0) * invL2;
      }
      if (mat_invLondon(count).MaxMaxNorm() > 0.0)
      {
        has_london_attr = true;
      }
    }

    // μ⁻¹ [k x]
    Mult(mat_muinv(count), wave_vector_cross, mat_muinvkx(count));

    // [k x]^T μ⁻¹ [k x]
    T.Transpose(wave_vector_cross);
    Mult(T, mat_muinvkx(count), mat_kxTmuinvkx(count));

    // [k x]
    mat_kx(count).Set(1.0, wave_vector_cross);

    count++;
  }

  // Every retained domain needs a material. loc_attr also holds ghost/neighbor attributes
  // that carry no material yet are not retained domains. Collect the material-less
  // attributes first, usually none, then flag only those on a locally-owned volume element
  // and reduce for the smallest globally-missing one.
  std::unordered_set<int> unmatched_attrs;
  for (const auto &[attr, idx] : loc_attr)
  {
    if (attr_mat[idx - 1] < 0)
    {
      unmatched_attrs.insert(attr);
    }
  }
  int missing_attr = std::numeric_limits<int>::max();
  for (int i = 0; i < mesh.GetNE() && !unmatched_attrs.empty(); i++)
  {
    const int attr = mesh.GetAttribute(i);
    if (unmatched_attrs.contains(attr))
    {
      missing_attr = std::min(missing_attr, attr);
    }
  }
  Mpi::GlobalMin(1, &missing_attr, mesh.GetComm());
  MFEM_VERIFY(missing_attr == std::numeric_limits<int>::max(),
              fmt::format("Mesh domain attribute {:d} has no corresponding entry in "
                          "config[\"Domains\"][\"Materials\"]!",
                          missing_attr));

  bool has_attr[4] = {has_losstan_attr, has_conductivity_attr, has_london_attr,
                      has_wave_attr};
  Mpi::GlobalOr(4, has_attr, mesh.GetComm());
  has_losstan_attr = has_attr[0];
  has_conductivity_attr = has_attr[1];
  has_london_attr = has_attr[2];
  has_wave_attr = has_attr[3];

  // The time domain has no frequency-dependent impedance, and no loss tangent.
  wave_axes.assign(nm, {});
  if (problem_type == ProblemType::DRIVEN || problem_type == ProblemType::EIGENMODE ||
      problem_type == ProblemType::BOUNDARYMODE)
  {
    for (std::size_t i = 0; i < nm; i++)
    {
      if (model_support[2 * nm + i])
      {
        wave_axes[i] = SetUpWaveAxes(materials[i], sdim);
      }
    }
  }
}

void MaterialOperator::SetUpPML(const std::vector<config::PMLData> &pml,
                                const std::vector<config::MaterialData> &materials,
                                ProblemType problem_type, const mfem::ParMesh &mesh,
                                int fe_order)
{
  attr_mat_bulk = attr_mat;
  if (pml.empty())
  {
    return;
  }

  // The PML is only defined for 3D frequency domain problems (IoData rejects PML regions
  // in transient simulations). Otherwise, the PML regions are treated as regular materials:
  // with a warning for static simulations, and silently on 2D meshes, which are the wave
  // port cross-section submeshes (SpaceOperator rejects PML regions for 2D simulations).
  if (problem_type != ProblemType::DRIVEN && problem_type != ProblemType::EIGENMODE)
  {
    Mpi::Warning(mesh.GetComm(),
                 "PML regions are only supported for 3D driven and eigenmode simulations "
                 "and are treated as regular materials!\n");
    return;
  }
  if (mesh.Dimension() != 3 || mesh.SpaceDimension() != 3)
  {
    return;
  }
  std::vector<int> pml_attributes;
  for (const auto &data : pml)
  {
    pml_attributes.insert(pml_attributes.end(), data.attributes.begin(),
                          data.attributes.end());
  }
  std::ranges::sort(pml_attributes);
  MFEM_VERIFY(std::ranges::adjacent_find(pml_attributes) == pml_attributes.end(),
              "PML attributes must not be specified in more than one PML block!");
  pml_layers.reserve(pml.size());
  for (const auto &data : pml)
  {
    pml_layers.emplace_back(data, pml_attributes, materials, this->mesh, attr_mat,
                            mat_muinv, mat_epsilon, mat_epsilon_imag, fe_order);
  }
  pml::CheckStretchContinuity(pml_layers, this->mesh);
  for (int i = 0; i < attr_mat_bulk.Size(); i++)
  {
    if (IsPMLCeedAttribute(i + 1))
    {
      attr_mat_bulk[i] = -1;
    }
  }
}

std::vector<int> MaterialOperator::GetPMLAttributes() const
{
  std::vector<int> attributes;
  for (const auto &layer : pml_layers)
  {
    attributes.insert(attributes.end(), layer.GetAttributes().begin(),
                      layer.GetAttributes().end());
  }
  std::ranges::sort(attributes);
  return attributes;
}

std::complex<double>
MaterialOperator::EvaluateFrequencyDependentPermittivityA2(std::size_t material_idx,
                                                           std::complex<double> s) const
{
  std::complex<double> value = 0.0;
  for (const auto &term : frequency_dependent_materials.at(material_idx).pole_terms)
  {
    MFEM_VERIFY(s != term.pole,
                "Material permittivity pole-residue evaluation is singular at s = pole!");
    value += term.residue * s * s / (s - term.pole);
  }
  return value + EvaluateNonRationalPermittivityA2(material_idx, s);
}

std::complex<double>
MaterialOperator::EvaluateNonRationalPermittivityA2(std::size_t material_idx,
                                                    std::complex<double> s) const
{
  const auto &terms = frequency_dependent_materials.at(material_idx).nonrational_terms;
  for (const auto &term : terms)
  {
    const auto *t = std::get_if<config::DjordjevicSarkarData>(&term);
    MFEM_VERIFY(!t || (s != -t->omega_lower && s != -t->omega_upper),
                "DjordjevicSarkar permittivity evaluation is singular at a frequency "
                "bound!");
  }
  return s * s * permittivity::Susceptibility(terms, s);
}

std::vector<std::complex<double>>
MaterialOperator::GetFrequencyDependentPermittivityPoles() const
{
  std::vector<std::complex<double>> poles;
  for (const auto &fd : frequency_dependent_materials)
  {
    if (!fd.support)
    {
      continue;
    }
    for (const auto &term : fd.pole_terms)
    {
      if (std::ranges::find(poles, term.pole) == poles.end())
      {
        poles.push_back(term.pole);
      }
    }
  }
  return poles;
}

std::vector<double> MaterialOperator::GetPermittivityResonances(std::size_t material_idx,
                                                                double omega_min,
                                                                double omega_max,
                                                                double half_widths) const
{
  std::vector<double> resonances;
  for (const auto &term : GetPermittivityPoleTerms(material_idx))
  {
    const double omega = term.pole.imag(), margin = -half_widths * term.pole.real();
    if (omega > 0.0 && omega >= omega_min - margin && omega <= omega_max + margin)
    {
      resonances.push_back(omega);
    }
  }
  return resonances;
}

std::array<double, 3> MaterialOperator::GetFloquetWaveVector(double omega) const
{
  std::array<double, 3> k_F = {0.0, 0.0, 0.0};
  if (!has_wave_attr)
  {
    return k_F;
  }
  const double scale = (floquet_omega_ref > 0.0) ? omega : 1.0;
  for (int d = 0; d < std::min(wave_vector.Size(), 3); d++)
  {
    k_F[d] = scale * wave_vector(d);
  }
  return k_F;
}

bool MaterialOperator::HasFrequencyDependentPermittivityA2() const
{
  return std::ranges::any_of(
      frequency_dependent_materials, [](const auto &fd)
      { return fd.support && (!fd.pole_terms.empty() || !fd.nonrational_terms.empty()); });
}

double MaterialOperator::GetMaxMuEpsilon() const
{
  double mu_eps_max = mat_mu_eps_max.Size() > 0 ? mat_mu_eps_max.Max() : 0.0;
  Mpi::GlobalMax(1, &mu_eps_max, mesh.GetComm());
  MFEM_VERIFY(mu_eps_max > 0.0 && mu_eps_max < mfem::infinity(),
              "Invalid material permeability or permittivity!");
  return mu_eps_max;
}

std::complex<double>
MaterialOperator::EvaluateFrequencyDependentPermittivity(std::size_t material_idx,
                                                         std::complex<double> s) const
{
  // The configured terms, not A2(s) / s²: A2 omits the exact zero poles folded into the
  // conductivity, which are part of the permittivity of the model (Drude).
  MFEM_VERIFY(s != 0.0, "Frequency-dependent permittivity evaluation requires s != 0!");
  const std::complex<double> eps =
      frequency_dependent_materials.at(material_idx).eps_inf +
      permittivity::Susceptibility(frequency_dependent_materials.at(material_idx).terms, s);
  MFEM_VERIFY(std::isfinite(eps.real()) && std::isfinite(eps.imag()),
              "Frequency-dependent permittivity of material "
                  << material_idx << " is singular at s = " << s << "!");
  return eps;
}

namespace
{

void SetIsotropic(double value, mfem::DenseMatrix &M)
{
  M = 0.0;
  for (int d = 0; d < M.Height(); d++)
  {
    M(d, d) = value;
  }
}

}  // namespace

int MaterialOperator::GetFrequencyDependentPermittivityModelMaterial(int attr) const
{
  for (std::size_t i = 0; i < frequency_dependent_materials.size(); i++)
  {
    const auto &attrs = frequency_dependent_materials[i].attributes;
    if (frequency_dependent_materials[i].model_support &&
        std::find(attrs.begin(), attrs.end(), attr) != attrs.end())
    {
      return static_cast<int>(i);
    }
  }
  return -1;
}

int MaterialOperator::GetLocalFrequencyDependentPermittivityModelMaterial(
    int local_mat) const
{
  MFEM_ASSERT(local_mat >= 0 && local_mat < local_mat_to_material.Size(),
              "Invalid local material index " << local_mat << "!");
  const int m = local_mat_to_material[local_mat];
  return frequency_dependent_materials[m].model_support ? m : -1;
}

mfem::DenseTensor MaterialOperator::EvaluatePermittivityReal(double omega) const
{
  return MapFrequencyDependentMaterials(
      mat_epsilon,
      [this, omega](std::size_t m, mfem::DenseMatrix &eps)
      {
        SetIsotropic(EvaluateFrequencyDependentPermittivity(m, {0.0, omega}).real(), eps);
      });
}

mfem::DenseTensor MaterialOperator::EvaluatePermittivityImag(double omega) const
{
  return MapFrequencyDependentMaterials(
      mat_epsilon_imag,
      [this, omega](std::size_t m, mfem::DenseMatrix &eps)
      {
        SetIsotropic(EvaluateFrequencyDependentPermittivity(m, {0.0, omega}).imag(), eps);
      });
}

mfem::DenseTensor MaterialOperator::EvaluateStoredEnergyPermittivity(double omega) const
{
  MFEM_VERIFY(
      HasStoredElectricEnergy(),
      "The stored-energy permittivity requires the stored electric energy of every "
      "frequency-dependent material; check HasStoredElectricEnergy before using it!");
  return MapFrequencyDependentMaterials(
      mat_epsilon, [this, omega](std::size_t m, mfem::DenseMatrix &eps)
      { SetIsotropic(GetFrequencyDependentStoredEnergyPermittivity(m, omega), eps); });
}

mfem::DenseTensor
MaterialOperator::EvaluateLightSpeed(double omega,
                                     const std::vector<std::size_t> &materials) const
{
  // Check every listed material on every process, not only where it is local, so that an
  // unsupported medium is reported consistently.
  std::vector<double> scale(frequency_dependent_materials.size(), 1.0);
  std::vector<bool> listed(scale.size(), false);
  for (auto m : materials)
  {
    const double eps = EvaluateFrequencyDependentPermittivity(m, {0.0, omega}).real();
    MFEM_VERIFY(eps > 0.0, "The wave speed of frequency-dependent material "
                               << m << " requires Re ε(iω) > 0, but Re ε = " << eps
                               << " at ω = " << omega << "!");
    scale[m] = std::sqrt(frequency_dependent_materials[m].eps_inf / eps);
    listed[m] = true;
  }
  return MapFrequencyDependentMaterials(mat_c0,
                                        [&](std::size_t m, mfem::DenseMatrix &c0)
                                        {
                                          if (listed[m])
                                          {
                                            c0 *= scale[m];
                                          }
                                        });
}

bool MaterialOperator::IsVacuum(int attr) const
{
  constexpr double threshold = 1.0 - 1.0e-6;
  return GetLightSpeedMax(attr) >= threshold &&
         GetLocalFrequencyDependentPermittivityModelMaterial(AttrToMat(attr)) < 0;
}

std::complex<double>
MaterialOperator::EvaluateFrequencyDependentWavePermittivity(std::size_t material_idx,
                                                             std::complex<double> s) const
{
  // ε(s) already contains the zero poles folded into the conductivity; only the user
  // conductivity, a free current, is added here.
  const auto &fd = frequency_dependent_materials.at(material_idx);
  MFEM_VERIFY(fd.sigma_isotropic, "The wave impedance of frequency-dependent material "
                                      << material_idx
                                      << " at a Floquet port requires a scalar "
                                         "Conductivity!");
  return EvaluateFrequencyDependentPermittivity(material_idx, s) + fd.sigma / s;
}

std::complex<double> MaterialOperator::EvaluateWaveScale(std::size_t material_idx,
                                                         std::size_t axes_idx,
                                                         std::complex<double> s) const
{
  // The zero poles are in ε(s), and not in the user conductivity σ.
  const auto &axes = GetWaveAxes(material_idx).at(axes_idx);
  const auto &fd = frequency_dependent_materials.at(material_idx);
  auto eps = (fd.terms.empty()
                  ? std::complex<double>(1.0, -axes.tandelta)
                  : EvaluateFrequencyDependentPermittivity(material_idx, s) / fd.eps_inf) +
             axes.sigma_eps / s;
  // Take the passive lossy limit on the negative-real branch cut: the outgoing root decays
  // below the plasma frequency.
  if (eps.imag() == 0.0)
  {
    eps.imag(-0.0);
  }
  return std::sqrt(eps);
}

bool MaterialOperator::HasStoredElectricEnergy(std::size_t material_idx) const
{
  return permittivity::HasStoredEnergy(
      frequency_dependent_materials.at(material_idx).terms);
}

const std::string &
MaterialOperator::GetStoredElectricEnergyReason(std::size_t material_idx) const
{
  static const std::string specified = "its stored electric energy is specified",
                           unspecified = "its PoleResidue terms specify no stored-energy "
                                         "realization";
  return HasStoredElectricEnergy(material_idx) ? specified : unspecified;
}

bool MaterialOperator::HasStoredElectricEnergy() const
{
  for (std::size_t m = 0; m < frequency_dependent_materials.size(); m++)
  {
    if (HasFrequencyDependentPermittivityModel(m) && !HasStoredElectricEnergy(m))
    {
      return false;
    }
  }
  return true;
}

bool MaterialOperator::HasStoredElectricEnergy(const std::vector<int> &attributes) const
{
  // The attributes of each material are global, so this is the same on every process.
  for (std::size_t m = 0; m < frequency_dependent_materials.size(); m++)
  {
    if (!HasFrequencyDependentPermittivityModel(m) || HasStoredElectricEnergy(m))
    {
      continue;
    }
    const auto &material_attributes = frequency_dependent_materials[m].attributes;
    if (std::ranges::any_of(attributes,
                            [&](int attr)
                            {
                              return std::ranges::find(material_attributes, attr) !=
                                     material_attributes.end();
                            }))
    {
      return false;
    }
  }
  return true;
}

double
MaterialOperator::GetFrequencyDependentStoredEnergyPermittivity(std::size_t material_idx,
                                                                double omega) const
{
  const double w = frequency_dependent_materials.at(material_idx).eps_inf +
                   GetFrequencyDependentStoredEnergySusceptibility(material_idx, omega);
  MFEM_VERIFY(std::isfinite(w), "Stored-energy permittivity of material "
                                    << material_idx << " is singular at ω = " << omega
                                    << "!");
  return w;
}

double
MaterialOperator::GetFrequencyDependentStoredEnergySusceptibility(std::size_t material_idx,
                                                                  double omega) const
{
  MFEM_VERIFY(std::isfinite(omega) && omega > 0.0,
              "The stored energy of a frequency-dependent material requires a finite "
              "positive frequency!");
  const auto &terms = frequency_dependent_materials.at(material_idx).terms;
  MFEM_VERIFY(!terms.empty(), "Material "
                                  << material_idx
                                  << " has no frequency-dependent permittivity model!");
  MFEM_VERIFY(HasStoredElectricEnergy(material_idx),
              "Material " << material_idx << " has no stored electric energy ("
                          << GetStoredElectricEnergyReason(material_idx)
                          << "); check HasStoredElectricEnergy before using it!");
  const double w = permittivity::StoredEnergySusceptibility(terms, omega);
  // Checked here, before any consumer weights an energy by it (0 · ∞ is NaN).
  MFEM_VERIFY(std::isfinite(w), "Stored-energy susceptibility of material "
                                    << material_idx << " is singular at ω = " << omega
                                    << "!");
  return w;
}

double MaterialOperator::GetFrequencyDependentSusceptibilityReal(std::size_t material_idx,
                                                                 double omega) const
{
  const double chi =
      permittivity::Susceptibility(frequency_dependent_materials.at(material_idx).terms,
                                   std::complex<double>(0.0, omega))
          .real();
  MFEM_VERIFY(std::isfinite(chi), "Susceptibility of material "
                                      << material_idx << " is singular at ω = " << omega
                                      << "!");
  return chi;
}

int MaterialOperator::GetFrequencyDependentPermittivityMaterial(int attr) const
{
  for (std::size_t i = 0; i < frequency_dependent_materials.size(); i++)
  {
    const auto &attrs = frequency_dependent_materials[i].attributes;
    if (HasFrequencyDependentPermittivityA2(i) &&
        std::find(attrs.begin(), attrs.end(), attr) != attrs.end())
    {
      return static_cast<int>(i);
    }
  }
  return -1;
}

double MaterialOperator::GetFrequencyDependentMaxMuEpsilon(std::complex<double> omega) const
{
  // Re ε(ω) = ε∞ + Re χ(iω), where the nonlinear system term is s² χ(s) at s = iω.
  double mu_eps_max = 0.0;
  for (std::size_t i = 0; i < frequency_dependent_materials.size(); i++)
  {
    if (frequency_dependent_materials[i].support && HasFrequencyDependentPermittivityA2(i))
    {
      const auto eps =
          EvaluateFrequencyDependentPermittivity(i, std::complex<double>(0.0, 1.0) * omega);
      const double w = omega.real();
      const double eps_re = (omega.imag() == 0.0 || w == 0.0)
                                ? eps.real()
                                : (omega * omega * eps).real() / (w * w);
      mu_eps_max = std::max(mu_eps_max, frequency_dependent_materials[i].mu_max * eps_re);
    }
  }
  return mu_eps_max;
}

MaterialOperator::FrequencyDependentBdrSplit
MaterialOperator::SplitCeedBdrAttributesByFrequencyDependentPermittivity(
    const mfem::Array<int> &bdr_attrs) const
{
  // Any configured model, including one with only zero poles (no nonlinear term): the
  // boundary condition depends on the complete permittivity.
  return SplitCeedBdrAttributes(
      bdr_attrs,
      [this](int attr) { return GetFrequencyDependentPermittivityModelMaterial(attr); });
}

MaterialOperator::FrequencyDependentBdrSplit
MaterialOperator::SplitCeedBdrAttributesByWaveAxes(const mfem::Array<int> &bdr_attrs) const
{
  return SplitCeedBdrAttributes(bdr_attrs,
                                [this](int attr)
                                {
                                  const int m = GetGlobalMaterial(attr);
                                  return GetWaveAxes(m).empty() ? -1 : m;
                                });
}

MaterialOperator::FrequencyDependentBdrSplit
MaterialOperator::SplitCeedBdrAttributes(const mfem::Array<int> &bdr_attrs,
                                         const std::function<int(int)> &material) const
{
  const std::size_t n = frequency_dependent_materials.size();
  std::vector<mfem::Array<int>> by_material(n);
  FrequencyDependentBdrSplit split;
  for (auto bdr_attr : bdr_attrs)
  {
    auto it = mesh.GetCeedBdrAttributes().find(bdr_attr);
    if (it == mesh.GetCeedBdrAttributes().end())
    {
      continue;
    }
    for (const auto &[nbr_attr, ceed_attr] : it->second)
    {
      const int m = material(nbr_attr);
      (m < 0 ? split.other : by_material[m]).Append(ceed_attr);
    }
  }
  std::unique_ptr<bool[]> present(new bool[std::max<std::size_t>(n, 1)]);
  for (std::size_t m = 0; m < n; m++)
  {
    present[m] = by_material[m].Size() > 0;
  }
  Mpi::GlobalOr(static_cast<int>(n), present.get(), mesh.GetComm());
  for (std::size_t m = 0; m < n; m++)
  {
    if (present[m])
    {
      split.materials.emplace_back(m, std::move(by_material[m]));
    }
  }
  return split;
}

void MaterialOperator::SetUpFloquetWaveVector(const config::PeriodicBoundaryData &periodic,
                                              ProblemType problem_type,
                                              const mfem::ParMesh &mesh)
{
  const int sdim = mesh.SpaceDimension();
  const double tol = std::numeric_limits<double>::epsilon();

  // Get Floquet wave vector (stored as member for access by FloquetPortData).
  wave_vector.SetSize(sdim);
  wave_vector = 0.0;
  MFEM_VERIFY(static_cast<int>(periodic.wave_vector.size()) >= sdim,
              "Floquet wave vector size must be at least the spatial dimension.");
  std::copy_n(periodic.wave_vector.begin(), sdim, wave_vector.GetData());
  has_wave_attr = (wave_vector.Norml2() > tol);

  MFEM_VERIFY(!has_wave_attr || problem_type == ProblemType::DRIVEN ||
                  problem_type == ProblemType::EIGENMODE,
              "Quasi-periodic Floquet boundary conditions are only available for "
              " frequency domain driven or eigenmode simulations!");
  MFEM_VERIFY(!has_wave_attr || sdim == 3,
              "Quasi-periodic Floquet periodic boundary conditions are only available "
              " in 3D!");

  // Store nondimensional reference angular frequency for frequency-dependent k_F scaling.
  // Already nondimensionalized in IoData::NondimensionalizeStandard.
  floquet_omega_ref = periodic.floquet_reference_freq;
  MFEM_VERIFY(floquet_omega_ref == 0.0 || problem_type == ProblemType::DRIVEN,
              "FloquetReferenceFrequency (frequency-dependent k_F) is only supported for "
              "driven simulations!");

  // Get mesh dimensions in x/y/z coordinates.
  mfem::Vector bbmin, bbmax;
  mesh::GetAxisAlignedBoundingBox(mesh, bbmin, bbmax);
  bbmax -= bbmin;

  // BZ wrapping: wrap Floquet wave vector to the first Brillouin zone [-π/L, π/L].
  // DISABLED when frequency scaling is active: the BZ offset is frequency-independent
  // but kF scales with ω, creating a mismatch at frequencies away from the reference.
  // Without wrapping, both volume and Floquet port use the unwrapped kF consistently.
  if (floquet_omega_ref == 0.0)
  {
    for (int i = 0; i < sdim; i++)
    {
      double half_bz = std::numbers::pi / bbmax[i];
      if (wave_vector[i] > half_bz || wave_vector[i] < -half_bz)
      {
        wave_vector[i] = std::remainder(wave_vector[i], 2.0 * half_bz);
      }
    }
  }

  // Save BZ-wrapped k_F, then convert to k₀ = k_F/ω for frequency-independent tensors.
  wave_vector_bz = wave_vector;
  if (floquet_omega_ref > 0.0)
  {
    wave_vector *= 1.0 / floquet_omega_ref;
  }

  // Matrix representation of cross product with wave vector (or k₀ when scaling active).
  // [k x] = | 0  -k3  k2|
  //         | k3  0  -k1|
  //         |-k2  k1  0 |
  // For 2D, the cross product is not defined; set to sdim x sdim zeros so that
  // subsequent Mult operations have matching dimensions.
  wave_vector_cross.SetSize(sdim);
  wave_vector_cross = 0.0;
  if (sdim == 3)
  {
    wave_vector_cross(0, 1) = -wave_vector[2];
    wave_vector_cross(0, 2) = wave_vector[1];
    wave_vector_cross(1, 0) = wave_vector[2];
    wave_vector_cross(1, 2) = -wave_vector[0];
    wave_vector_cross(2, 0) = -wave_vector[1];
    wave_vector_cross(2, 1) = wave_vector[0];
  }
}

mfem::Array<int> MaterialOperator::GetBdrAttributeToMaterial() const
{
  // Construct map from all (contiguous) local libCEED boundary attributes to the material
  // index in the neighboring element.
  mfem::Array<int> bdr_attr_mat(mesh.MaxCeedBdrAttribute());
  bdr_attr_mat = -1;
  for (const auto &[attr, bdr_attr_map] : mesh.GetCeedBdrAttributes())
  {
    for (const auto &[nbr_attr, ceed_attr] : bdr_attr_map)
    {
      MFEM_ASSERT(ceed_attr > 0 && ceed_attr <= bdr_attr_mat.Size(),
                  "Invalid libCEED boundary attribute " << ceed_attr << "!");
      bdr_attr_mat[ceed_attr - 1] = AttrToMat(nbr_attr);
    }
  }
  return bdr_attr_mat;
}

void RotateMaterialDefinitions(std::vector<config::MaterialData> &materials,
                               const mfem::Vector &e1, const mfem::Vector &e2,
                               const mfem::Vector &normal)
{
  // Build the 3x2 rotation R = [e1 | e2] mapping local 2D → global 3D.
  mfem::DenseMatrix R(3, 2);
  for (int d = 0; d < 3; d++)
  {
    R(d, 0) = e1(d);
    R(d, 1) = e2(d);
  }

  // Rotate a 3x3 symmetric M into the local frame and encode the result as a
  // SymmetricMatrixData<3>. The rotated tensor is block-diagonal in the local frame:
  //   leading 2x2 = R^T M R   (in-plane)
  //   (2, 2)     = n^T M n    (out-of-plane), or 1 / (n^T M⁻¹ n) with inverse_normal
  //   cross terms 0.
  // We represent the 2x2 block via its 2x2 eigendecomposition (two unit eigenvectors
  // lifted to 3D with a trailing 0) and the scalar out-of-plane via (0, 0, 1). For the
  // permeability, the 2D mode solve takes the inverse of the in-plane block, (μₜₜ)⁻¹, and
  // the out-of-plane component of the inverse, (μ⁻¹)ₙₙ, as for a 2D mesh (see
  // mode_assembly::GetTransverseInvPermeability), dropping the terms which couple the
  // normal and in-plane parts of the magnetic field of a tilted μ.
  auto Rotated = [&](const mfem::DenseMatrix &M3, bool inverse_normal)
  {
    mfem::DenseMatrix temp(3, 2), A(2, 2);
    Mult(M3, R, temp);
    MultAtB(R, temp, A);
    const double a = A(0, 0), b = 0.5 * (A(0, 1) + A(1, 0)), d = A(1, 1);
    const double tr = a + d;
    const double disc = std::sqrt(std::max(0.25 * (a - d) * (a - d) + b * b, 0.0));
    double s1 = 0.5 * tr + disc, s2 = 0.5 * tr - disc;
    std::array<double, 2> w1, w2;
    const double scale = std::abs(a) + std::abs(d) + 1.0;
    if (std::abs(b) > 1.0e-14 * scale)
    {
      // Eigenvector for s1: proportional to (b, s1 - a) (or (s1 - d, b)).
      double nx = s1 - d, ny = b;
      const double nrm = std::sqrt(nx * nx + ny * ny);
      w1 = {nx / nrm, ny / nrm};
      w2 = {-w1[1], w1[0]};
    }
    else
    {
      // Already diagonal; eigenvalues are a and d themselves.
      s1 = a;
      s2 = d;
      w1 = {1.0, 0.0};
      w2 = {0.0, 1.0};
    }
    double sn = M3.InnerProduct(normal, normal);
    if (inverse_normal)
    {
      mfem::DenseMatrix M3inv(M3);
      M3inv.Invert();
      sn = 1.0 / M3inv.InnerProduct(normal, normal);
    }
    config::SymmetricMatrixData<3> out(0.0);
    out.s = {s1, s2, sn};
    out.v = {{{w1[0], w1[1], 0.0}, {w2[0], w2[1], 0.0}, {0.0, 0.0, 1.0}}};
    return out;
  };

  // An isotropic tensor is invariant under rotation. It stays exactly isotropic, not
  // isotropic up to the roundoff of the rotation, so that checks which require a scalar
  // property (frequency-dependent materials) hold in every frame.
  auto Rotate = [&](config::SymmetricMatrixData<3> &data, bool inverse_normal = false)
  {
    data = internal::mat::IsIsotropic(data)
               ? config::SymmetricMatrixData<3>(data.s[0])
               : Rotated(internal::mat::ToDenseMatrix(data), inverse_normal);
  };
  for (auto &data : materials)
  {
    Rotate(data.mu_r, true);
    Rotate(data.epsilon_r);
    Rotate(data.tandelta);
    Rotate(data.sigma);
    // `lambda_L` is a scalar length; unchanged by rotation.
  }
}

void WarnTiltedPermeability(const std::vector<config::MaterialData> &materials,
                            const mfem::Vector &normal, const mfem::Mesh *mesh,
                            MPI_Comm comm, const std::string &where)
{
  // The materials of the elements of the cross-section, on any process.
  std::vector<int> used(materials.size(), 0);
  for (int e = 0; mesh && e < mesh->GetNE(); e++)
  {
    const int attr = mesh->GetAttribute(e);
    for (std::size_t i = 0; i < materials.size(); i++)
    {
      const auto &attrs = materials[i].attributes;
      used[i] = used[i] || (std::ranges::find(attrs, attr) != attrs.end());
    }
  }
  Mpi::GlobalMax(static_cast<int>(used.size()), used.data(), comm);
  mfem::Vector n(normal), mu_n(3);
  n /= n.Norml2();
  std::vector<int> attributes;
  for (std::size_t i = 0; i < materials.size(); i++)
  {
    const auto &mu_r = materials[i].mu_r;
    if (!used[i] || internal::mat::IsIsotropic(mu_r))
    {
      continue;
    }
    const auto mu = internal::mat::ToDenseMatrix(mu_r);
    mu.Mult(n, mu_n);
    mu_n.Add(-(n * mu_n), n);
    if (mu_n.Norml2() > 1.0e-6 * mu.FNorm())
    {
      attributes.insert(attributes.end(), materials[i].attributes.begin(),
                        materials[i].attributes.end());
    }
  }
  if (!attributes.empty())
  {
    std::ranges::sort(attributes);
    Mpi::Warning(
        "The permeability of the materials with attributes {} has no principal axis along "
        "the normal of {}: the 2D mode solve keeps the inverse of the in-plane part of μ "
        "and "
        "the normal part of μ⁻¹, and drops the terms which couple the normal and in-plane "
        "parts of the magnetic field. The propagation constant of the modes with the "
        "electric field along a principal axis in the plane is then exact, but not their "
        "field, nor the impedances and wave port S-parameters computed from it.\n",
        fmt::join(attributes, ", "), where);
  }
}

MaterialPropertyCoefficient::MaterialPropertyCoefficient(int attr_max)
{
  attr_mat.SetSize(attr_max);
  attr_mat = -1;
}

MaterialPropertyCoefficient::MaterialPropertyCoefficient(
    const mfem::Array<int> &attr_mat_, const mfem::DenseTensor &mat_coeff_, double a)
  : attr_mat(attr_mat_), mat_coeff(mat_coeff_)
{
  *this *= a;
}

bool MaterialPropertyCoefficient::IsExactlyZero() const
{
  const auto *data = mat_coeff.Data();
  for (int i = 0; i < mat_coeff.TotalSize(); i++)
  {
    if (data[i] != 0.0)
    {
      return false;
    }
  }
  return true;
}

bool MaterialPropertyCoefficient::IsSymmetric() const
{
  for (int k = 0; k < mat_coeff.SizeK(); k++)
  {
    double max = 0.0;
    for (int i = 0; i < mat_coeff.SizeI(); i++)
    {
      for (int j = 0; j < mat_coeff.SizeJ(); j++)
      {
        max = std::max(max, std::abs(mat_coeff(i, j, k)));
      }
    }
    for (int i = 0; i < mat_coeff.SizeI(); i++)
    {
      for (int j = i + 1; j < mat_coeff.SizeJ(); j++)
      {
        if (std::abs(mat_coeff(i, j, k) - mat_coeff(j, i, k)) > 1.0e-12 * max)
        {
          return false;
        }
      }
    }
  }
  return true;
}

void MaterialPropertyCoefficient::AddNonzeroAttributes(std::vector<int> &attr_list) const
{
  const int mat_size = mat_coeff.SizeI() * mat_coeff.SizeJ();
  const auto *data = mat_coeff.Data();
  for (int i = 0; i < attr_mat.Size(); i++)
  {
    const int k = attr_mat[i];
    if (k < 0)
    {
      // Attributes with no assigned material use a zero coefficient.
      continue;
    }
    MFEM_ASSERT(k < mat_coeff.SizeK(),
                "Invalid attribute material property for MaterialPropertyCoefficient ("
                    << k << " vs. " << mat_coeff.SizeK() << ")!");
    for (int j = 0; j < mat_size; j++)
    {
      if (data[mat_size * k + j] != 0.0)
      {
        attr_list.push_back(i + 1);
        break;
      }
    }
  }
}

namespace
{

void UpdateProperty(mfem::DenseTensor &mat_coeff, int k, double coeff, double a)
{
  // Constant diagonal coefficient.
  if (mat_coeff.SizeI() == 0 && mat_coeff.SizeJ() == 0)
  {
    // Initialize the coefficient material properties.
    MFEM_VERIFY(k == 0 && mat_coeff.SizeK() == 1,
                "Unexpected initial size for MaterialPropertyCoefficient!");
    mat_coeff.SetSize(1, 1, mat_coeff.SizeK());
    mat_coeff(0, 0, k) = a * coeff;
  }
  else
  {
    MFEM_VERIFY(mat_coeff.SizeI() == mat_coeff.SizeJ(),
                "Invalid dimensions for MaterialPropertyCoefficient update!");
    for (int i = 0; i < mat_coeff.SizeI(); i++)
    {
      mat_coeff(i, i, k) += a * coeff;
    }
  }
}

void UpdateProperty(mfem::DenseTensor &mat_coeff, int k, const mfem::DenseMatrix &coeff,
                    double a)
{
  if (mat_coeff.SizeI() == 0 && mat_coeff.SizeJ() == 0)
  {
    // Initialize the coefficient material properties.
    MFEM_VERIFY(k == 0 && mat_coeff.SizeK() == 1,
                "Unexpected initial size for MaterialPropertyCoefficient!");
    mat_coeff.SetSize(coeff.Height(), coeff.Width(), mat_coeff.SizeK());
    mat_coeff(k).Set(a, coeff);
  }
  else if (coeff.Height() == mat_coeff.SizeI() && coeff.Width() == mat_coeff.SizeJ())
  {
    // Add as full matrix.
    mat_coeff(k).Add(a, coeff);
  }
  else if (coeff.Height() == 1 && coeff.Width() == 1)
  {
    // Add as diagonal.
    UpdateProperty(mat_coeff, k, coeff(0, 0), a);
  }
  else if (mat_coeff.SizeI() == 1 && mat_coeff.SizeJ() == 1)
  {
    // Convert to matrix coefficient and previous data add as diagonal.
    mfem::DenseTensor mat_coeff_scalar(mat_coeff);
    mat_coeff.SetSize(coeff.Height(), coeff.Width(), mat_coeff_scalar.SizeK());
    mat_coeff = 0.0;
    for (int l = 0; l < mat_coeff.SizeK(); l++)
    {
      UpdateProperty(mat_coeff, l, mat_coeff_scalar(0, 0, l), 1.0);
    }
    mat_coeff(k).Add(a, coeff);
  }
  else
  {
    MFEM_ABORT("Invalid dimensions when updating material property at index " << k << "!");
  }
}

bool Equals(const mfem::DenseMatrix &mat_coeff, double coeff, double a)
{
  MFEM_VERIFY(mat_coeff.Height() == mat_coeff.Width(),
              "Invalid dimensions for MaterialPropertyCoefficient update!");
  constexpr double tol = 1.0e-9;
  for (int i = 0; i < mat_coeff.Height(); i++)
  {
    if (std::abs(mat_coeff(i, i) - a * coeff) >= tol * std::abs(mat_coeff(i, i)))
    {
      return false;
    }
    for (int j = 0; j < mat_coeff.Width(); j++)
    {
      if (j != i && std::abs(mat_coeff(i, j)) > 0.0)
      {
        return false;
      }
    }
  }
  return true;
}

bool Equals(const mfem::DenseMatrix &mat_coeff, const mfem::DenseMatrix &coeff, double a)
{
  if (coeff.Height() == 1 && coeff.Width() == 1)
  {
    return Equals(mat_coeff, coeff(0, 0), a);
  }
  // A stored scalar s stands for s I, so a tensor equals it only if it equals s I. A tensor
  // of another shape is not equal.
  mfem::DenseMatrix T;
  if (mat_coeff.Height() == 1 && mat_coeff.Width() == 1 && coeff.Height() == coeff.Width())
  {
    T.Diag(mat_coeff(0, 0), coeff.Height());
  }
  else if (mat_coeff.Height() == coeff.Height() && mat_coeff.Width() == coeff.Width())
  {
    T = mat_coeff;
  }
  else
  {
    return false;
  }
  constexpr double tol = 1.0e-9;
  const double norm = T.MaxMaxNorm();
  T.Add(-a, coeff);
  return (T.MaxMaxNorm() < tol * norm);
}

}  // namespace

void MaterialPropertyCoefficient::AddCoefficient(const mfem::Array<int> &attr_mat_,
                                                 const mfem::DenseTensor &mat_coeff_,
                                                 double a)
{
  if (empty())
  {
    MFEM_VERIFY(attr_mat_.Size() == attr_mat.Size(),
                "Invalid resize of attribute to material property map in "
                "MaterialPropertyCoefficient::AddCoefficient!");
    attr_mat = attr_mat_;
    mat_coeff = mat_coeff_;
    *this *= a;
  }
  else if (attr_mat_ == attr_mat)
  {
    MFEM_VERIFY(mat_coeff_.SizeK() == mat_coeff.SizeK(),
                "Invalid dimensions for MaterialPropertyCoefficient::AddCoefficient!");
    for (int k = 0; k < mat_coeff.SizeK(); k++)
    {
      UpdateProperty(mat_coeff, k, mat_coeff_(k), a);
    }
  }
  else
  {
    for (int k = 0; k < mat_coeff_.SizeK(); k++)
    {
      // Get list of all attributes which use this material property.
      mfem::Array<int> attr_list;
      attr_list.Reserve(attr_mat_.Size());
      for (int i = 0; i < attr_mat_.Size(); i++)
      {
        if (attr_mat_[i] == k)
        {
          attr_list.Append(i + 1);
        }
      }

      // Add or update the material property.
      AddMaterialProperty(attr_list, mat_coeff_(k), a);
    }
  }
}

template <typename T>
void MaterialPropertyCoefficient::AddMaterialProperty(const mfem::Array<int> &attr_list,
                                                      const T &coeff, double a)
{
  // Preprocess the attribute list. If the given attributes already have material properties
  // assigned, then they all need to point to the same material, which is updated (after
  // being split off if other attributes share it). Otherwise a new material is added for
  // these attributes.
  if (attr_list.Size() == 0)
  {
    // No attributes, nothing to add.
    return;
  }

  for (auto attr : attr_list)
  {
    MFEM_VERIFY(attr >= 1 && attr <= attr_mat.Size(),
                "Out of bounds access for attribute "
                    << attr << " in MaterialPropertyCoefficient::AddMaterialProperty!");
  }
  int mat_idx = attr_mat[attr_list[0] - 1];
  for (auto attr : attr_list)
  {
    MFEM_VERIFY(mat_idx == attr_mat[attr - 1],
                "All attributes for MaterialPropertyCoefficient::AddMaterialProperty "
                "must correspond to the same existing material, or all to none!");
  }

  if (mat_idx >= 0)
  {
    // The material may be shared with attributes outside of the list (equal properties
    // share an entry). Updating it in place would add the term to those attributes too, so
    // give the listed attributes their own copy first.
    bool shared = false;
    for (int i = 0; i < attr_mat.Size() && !shared; i++)
    {
      shared = (attr_mat[i] == mat_idx && attr_list.Find(i + 1) < 0);
    }
    if (shared)
    {
      const mfem::DenseTensor mat_coeff_backup(mat_coeff);
      mat_coeff.SetSize(mat_coeff_backup.SizeI(), mat_coeff_backup.SizeJ(),
                        mat_coeff_backup.SizeK() + 1);
      for (int k = 0; k < mat_coeff_backup.SizeK(); k++)
      {
        mat_coeff(k).Set(1.0, mat_coeff_backup(k));
      }
      mat_coeff(mat_coeff.SizeK() - 1).Set(1.0, mat_coeff_backup(mat_idx));
      mat_idx = mat_coeff.SizeK() - 1;
      for (auto attr : attr_list)
      {
        attr_mat[attr - 1] = mat_idx;
      }
    }
  }
  else
  {
    // Check if we can reuse an existing material.
    for (int k = 0; k < mat_coeff.SizeK(); k++)
    {
      if (Equals(mat_coeff(k), coeff, a))
      {
        mat_idx = k;
        break;
      }
    }
    if (mat_idx < 0)
    {
      // Append a new material and assign the attributes to it.
      const mfem::DenseTensor mat_coeff_backup(mat_coeff);
      mat_coeff.SetSize(mat_coeff_backup.SizeI(), mat_coeff_backup.SizeJ(),
                        mat_coeff_backup.SizeK() + 1);
      for (int k = 0; k < mat_coeff_backup.SizeK(); k++)
      {
        mat_coeff(k).Set(1.0, mat_coeff_backup(k));
      }
      mat_idx = mat_coeff.SizeK() - 1;
    }
    mat_coeff(mat_idx) = 0.0;  // Zero out so we can add

    // Assign all attributes to this new material.
    for (auto attr : attr_list)
    {
      attr_mat[attr - 1] = mat_idx;
    }
  }
  UpdateProperty(mat_coeff, mat_idx, coeff, a);
}

MaterialPropertyCoefficient &MaterialPropertyCoefficient::operator*=(double a)
{
  for (int k = 0; k < mat_coeff.SizeK(); k++)
  {
    mat_coeff(k) *= a;
  }
  return *this;
}

void MaterialPropertyCoefficient::RestrictCoefficient(const mfem::Array<int> &attr_list)
{
  // Create a new material property coefficient with materials corresponding to only the
  // unique ones in the given attribute list.
  const mfem::Array<int> attr_mat_orig(attr_mat);
  const mfem::DenseTensor mat_coeff_orig(mat_coeff);
  attr_mat = -1;
  mat_coeff.SetSize(mat_coeff_orig.SizeI(), mat_coeff_orig.SizeJ(), 0);
  for (auto attr : attr_list)
  {
    if (attr_mat[attr - 1] >= 0)
    {
      // Attribute has already been processed.
      continue;
    }

    // Find all attributes in restricted list of attributes which map to this material index
    // and process them together. Attributes without a material (for example the PML
    // attributes for the bulk attribute map) have none in the restricted coefficient.
    const int orig_mat_idx = attr_mat_orig[attr - 1];
    if (orig_mat_idx < 0)
    {
      continue;
    }
    const int new_mat_idx = mat_coeff.SizeK();
    for (auto attr2 : attr_list)
    {
      if (attr_mat_orig[attr2 - 1] == orig_mat_idx)
      {
        attr_mat[attr2 - 1] = new_mat_idx;
      }
    }

    // Append the new material property.
    const mfem::DenseTensor mat_coeff_backup(mat_coeff);
    mat_coeff.SetSize(mat_coeff_backup.SizeI(), mat_coeff_backup.SizeJ(),
                      mat_coeff_backup.SizeK() + 1);
    for (int k = 0; k < mat_coeff_backup.SizeK(); k++)
    {
      mat_coeff(k).Set(1.0, mat_coeff_backup(k));
    }
    mat_coeff(new_mat_idx).Set(1.0, mat_coeff_orig(orig_mat_idx));
  }
}

void MaterialPropertyCoefficient::NormalProjectedCoefficient(const mfem::Vector &normal)
{
  if (mat_coeff.SizeI() == 1 && mat_coeff.SizeJ() == 1)
  {
    // A scalar s stands for s I, whose projection is s |n|².
    *this *= normal * normal;
    return;
  }
  mfem::DenseTensor mat_coeff_backup(mat_coeff);
  mat_coeff.SetSize(1, 1, mat_coeff_backup.SizeK());
  for (int k = 0; k < mat_coeff.SizeK(); k++)
  {
    mat_coeff(k) = mat_coeff_backup(k).InnerProduct(normal, normal);
  }
}

template void MaterialPropertyCoefficient::AddMaterialProperty(const mfem::Array<int> &,
                                                               const mfem::DenseMatrix &,
                                                               double);
template void MaterialPropertyCoefficient::AddMaterialProperty(const mfem::Array<int> &,
                                                               const double &, double);

// Explicit template instantiations for internal::mat functions.
template bool internal::mat::IsOrthonormal(const config::SymmetricMatrixData<3> &);
template bool internal::mat::IsValid(const config::SymmetricMatrixData<3> &);
template bool internal::mat::IsIsotropic(const config::SymmetricMatrixData<3> &);
template bool internal::mat::IsIdentity(const config::SymmetricMatrixData<3> &);
template mfem::DenseMatrix
internal::mat::ToDenseMatrix(const config::SymmetricMatrixData<3> &);

}  // namespace palace
