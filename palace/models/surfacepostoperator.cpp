// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "surfacepostoperator.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <optional>
#include <set>
#include <string>
#include <vector>
#include <fmt/format.h>
#include <fmt/ranges.h>
#include "fem/gridfunction.hpp"
#include "fem/integrator.hpp"
#include "linalg/vector.hpp"
#include "models/materialoperator.hpp"
#include "models/strattonchu.hpp"
#include "utils/communication.hpp"
#include "utils/constants.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"
#include "utils/prettyprint.hpp"
#include "utils/timer.hpp"

namespace palace
{

using namespace std::complex_literals;

namespace
{

bool IsSupportedSurfaceFunctionalDimension(const mfem::ParMesh &mesh)
{
  return (mesh.Dimension() == 2 && mesh.SpaceDimension() == 2) ||
         (mesh.Dimension() == 3 && mesh.SpaceDimension() == 3);
}

bool IsSupportedSurfaceFluxDimension(const mfem::ParMesh &mesh)
{
  // The libCEED surface-flux kernels currently implement 3D surface integrals. 2D line
  // flux semantics remain on the legacy path explicitly rather than by silent invalid
  // fallback.
  return mesh.Dimension() == 3 && mesh.SpaceDimension() == 3;
}

void RequireCeedSurfaceFunctional(const SurfaceFunctional *func, const std::string &what)
{
  MFEM_VERIFY(func && func->IsValid(), "libCEED postprocessing was expected for " + what +
                                           ", but SurfaceFunctional could not assemble!");
}

template <typename T>
mfem::Array<int> SetUpBoundaryProperties(const T &data,
                                         const mfem::Array<int> &bdr_attr_marker)
{
  mfem::Array<int> attr_list;
  attr_list.Reserve(static_cast<int>(data.attributes.size()));
  std::set<int> bdr_warn_list;
  for (auto attr : data.attributes)
  {
    // MFEM_VERIFY(attr > 0 && attr <= bdr_attr_max,
    //             "Boundary postprocessing attribute tags must be non-negative and "
    //             "correspond to attributes in the mesh!");
    // MFEM_VERIFY(bdr_attr_marker[attr - 1],
    //             "Unknown boundary postprocessing attribute " << attr << "!");
    if (attr <= 0 || attr > bdr_attr_marker.Size() || !bdr_attr_marker[attr - 1])
    {
      bdr_warn_list.insert(attr);
    }
    else
    {
      attr_list.Append(attr);
    }
  }
  if (!bdr_warn_list.empty())
  {
    Mpi::Print("\n");
    Mpi::Warning(
        "Unknown boundary postprocessing attributes!\nSolver will just ignore them!");
    utils::PrettyPrint(bdr_warn_list, "Boundary attribute list:");
    Mpi::Print("\n");
  }
  return attr_list;
}

// Amplitudes of the interface energy per quadrature point and evaluated side (see
// SurfacePostOperator::GetInterfaceAmplitudeMaps).
int InterfaceAmplitudesPerPoint(InterfaceDielectric type, int sdim)
{
  switch (type)
  {
    case InterfaceDielectric::DEFAULT:
      return sdim;
    case InterfaceDielectric::SA:
      return sdim + 1;
    case InterfaceDielectric::MA:
    case InterfaceDielectric::MS:
      break;
  }
  return 1;
}

}  // namespace

SurfacePostOperator::SurfaceFluxData::SurfaceFluxData(
    const config::SurfaceFluxData &data, const mfem::ParMesh &mesh,
    const mfem::Array<int> &bdr_attr_marker)
{
  // Store boundary attributes for this postprocessing boundary.
  attr_list = SetUpBoundaryProperties(data, bdr_attr_marker);

  // Store the type of flux.
  switch (data.type)
  {
    case SurfaceFlux::ELECTRIC:
      type = SurfaceFlux::ELECTRIC;
      break;
    case SurfaceFlux::MAGNETIC:
      type = SurfaceFlux::MAGNETIC;
      break;
    case SurfaceFlux::POWER:
      type = SurfaceFlux::POWER;
      break;
  }

  // Store information about the global direction for orientation. Note the true boundary
  // normal is used in calculating the flux, this is just used to determine the sign.
  two_sided = data.two_sided;
  if (!two_sided)
  {
    center.SetSize(mesh.SpaceDimension());
    if (data.no_center)
    {
      // Compute the center as the bounding box centroid for all boundary elements making up
      // this postprocessing boundary.
      mfem::Vector bbmin, bbmax;
      mesh::GetAxisAlignedBoundingBox(
          mesh, mesh::AttrToMarker(bdr_attr_marker.Size(), attr_list), true, bbmin, bbmax);
      for (int d = 0; d < mesh.SpaceDimension(); d++)
      {
        center(d) = 0.5 * (bbmin(d) + bbmax(d));
      }
    }
    else
    {
      std::copy_n(data.center.begin(), mesh.SpaceDimension(), center.begin());
    }
  }
}

std::unique_ptr<mfem::Coefficient> SurfacePostOperator::SurfaceFluxData::GetCoefficient(
    const mfem::ParGridFunction *E, const mfem::ParGridFunction *B,
    const MaterialOperator &mat_op, const mfem::DenseTensor *epsilon) const
{
  switch (type)
  {
    case SurfaceFlux::ELECTRIC:
      return std::make_unique<
          RestrictedCoefficient<BdrSurfaceFluxCoefficient<SurfaceFlux::ELECTRIC>>>(
          attr_list, E, nullptr, mat_op, two_sided, center, 1.0, epsilon);
    case SurfaceFlux::MAGNETIC:
      return std::make_unique<
          RestrictedCoefficient<BdrSurfaceFluxCoefficient<SurfaceFlux::MAGNETIC>>>(
          attr_list, nullptr, B, mat_op, two_sided, center);
    case SurfaceFlux::POWER:
      return std::make_unique<
          RestrictedCoefficient<BdrSurfaceFluxCoefficient<SurfaceFlux::POWER>>>(
          attr_list, E, B, mat_op, two_sided, center);
  }
  return {};
}

SurfacePostOperator::InterfaceDielectricData::InterfaceDielectricData(
    const config::InterfaceDielectricData &data, const mfem::ParMesh &mesh,
    const mfem::Array<int> &bdr_attr_marker)
{
  // Store boundary attributes for this postprocessing boundary.
  attr_list = SetUpBoundaryProperties(data, bdr_attr_marker);

  // Calculate surface dielectric loss according to the formulas from J. Wenner et al.,
  // Surface loss simulations of superconducting coplanar waveguide resonators, Appl. Phys.
  // Lett. (2011). If only a general layer permittivity is specified and not any special
  // metal-air (MA), metal-substrate (MS), or substrate-air (SA) permittivity, compute the
  // numerator of the participation ratio according to the regular formula
  //                       p * E_elec = 1/2 t Re{∫ (ε E)ᴴ E_m dS} .
  switch (data.type)
  {
    case InterfaceDielectric::DEFAULT:
      type = InterfaceDielectric::DEFAULT;
      break;
    case InterfaceDielectric::MA:
      type = InterfaceDielectric::MA;
      break;
    case InterfaceDielectric::MS:
      type = InterfaceDielectric::MS;
      break;
    case InterfaceDielectric::SA:
      type = InterfaceDielectric::SA;
      break;
  }
  t = data.t;
  epsilon = data.epsilon_r;
  tandelta = data.tandelta;
}

std::unique_ptr<mfem::Coefficient>
SurfacePostOperator::InterfaceDielectricData::GetCoefficient(
    const GridFunction &E, const MaterialOperator &mat_op,
    const mfem::DenseTensor *epsilon_s) const
{
  switch (type)
  {
    case InterfaceDielectric::DEFAULT:
      return std::make_unique<RestrictedCoefficient<
          InterfaceDielectricCoefficient<InterfaceDielectric::DEFAULT>>>(
          attr_list, E, mat_op, t, epsilon, &sum_sides_marker);
    case InterfaceDielectric::MA:
      return std::make_unique<
          RestrictedCoefficient<InterfaceDielectricCoefficient<InterfaceDielectric::MA>>>(
          attr_list, E, mat_op, t, epsilon, &sum_sides_marker);
    case InterfaceDielectric::MS:
      return std::make_unique<
          RestrictedCoefficient<InterfaceDielectricCoefficient<InterfaceDielectric::MS>>>(
          attr_list, E, mat_op, t, epsilon, &sum_sides_marker, epsilon_s);
    case InterfaceDielectric::SA:
      return std::make_unique<
          RestrictedCoefficient<InterfaceDielectricCoefficient<InterfaceDielectric::SA>>>(
          attr_list, E, mat_op, t, epsilon);
  }
  return {};  // For compiler warning
}

SurfacePostOperator::ConductorLossData::ConductorLossData(
    const config::ConductorLossData &data, const mfem::Array<int> &bdr_attr_marker)
  : Rs(data.Rs), thin_film(data.thin_film)
{
  // Store boundary attributes for this postprocessing boundary.
  attr_list = SetUpBoundaryProperties(data, bdr_attr_marker);
}

SurfacePostOperator::FarFieldData::FarFieldData(const config::FarFieldPostData &data,
                                                const mfem::ParMesh &mesh,
                                                const mfem::Array<int> &bdr_attr_marker)
  : thetaphis(data.thetaphis)
{
  // Store boundary attributes for this postprocessing boundary.
  attr_list = SetUpBoundaryProperties(data, bdr_attr_marker);
  if (attr_list.Size() == 0)
  {
    return;
  }

  // An interior integration surface (for example around a radiator or scatterer inside a
  // PML) is traced from the side of each face facing the center of its bounding box (see
  // SurfaceFunctional), which only the libCEED path supports.
  const auto marker = mesh::AttrToMarker(bdr_attr_marker.Size(), attr_list);
  for (int i = 0; i < mesh.GetNBE() && !interior; i++)
  {
    if (!marker[mesh.GetBdrAttribute(i) - 1])
    {
      continue;
    }
    int f, o;
    mesh.GetBdrElementFace(i, &f, &o);
    interior = !mesh.GetFaceInformation(f).IsBoundary();
  }
  Mpi::GlobalOr(1, &interior, mesh.GetComm());
  if (!interior)
  {
    return;
  }

  // The side of a face of an interior surface is undefined when the face lies on a plane
  // through the center of the bounding box, as for a single plane across a periodic cell:
  // it would then depend on the element numbering.
  mfem::Vector bbmin, bbmax;
  mesh::GetAxisAlignedBoundingBox(mesh, marker, true, bbmin, bbmax);
  mfem::Vector x0(bbmin);
  x0 += bbmax;
  x0 *= 0.5;
  const double tol = 1.0e-6 * bbmin.DistanceTo(bbmax);
  const int sdim = mesh.SpaceDimension();
  bool undefined = false;
  for (int i = 0; i < mesh.GetNBE() && !undefined; i++)
  {
    if (!marker[mesh.GetBdrAttribute(i) - 1])
    {
      continue;
    }
    int f, o;
    mesh.GetBdrElementFace(i, &f, &o);
    if (mesh.GetFaceInformation(f).IsBoundary())
    {
      continue;
    }
    mfem::IsoparametricTransformation T;
    mesh.GetBdrElementTransformation(i, &T);
    const auto &ip = mfem::Geometries.GetCenter(T.GetGeometryType());
    T.SetIntPoint(&ip);
    double n_data[3], dx_data[3];
    mfem::Vector n(n_data, sdim), dx(dx_data, sdim);
    BdrGridFunctionCoefficient::GetNormal(T, n, false);
    T.Transform(ip, dx);
    dx -= x0;
    undefined = (std::abs(n * dx) <= tol);
  }
  Mpi::GlobalOr(1, &undefined, mesh.GetComm());
  MFEM_VERIFY(!undefined,
              "A face of the interior far-field surface lies on a plane through the center "
              "of the bounding box of the surface, which leaves the side it is traced from "
              "undefined: use an exterior boundary, a plane on each side of the structure, "
              "or a closed surface!");
}

SurfacePostOperator::SurfacePostOperator(const config::BoundaryPostData &postpro,
                                         ProblemType problem_type,
                                         const MaterialOperator &mat_op,
                                         mfem::ParFiniteElementSpace &h1_fespace,
                                         mfem::ParFiniteElementSpace &nd_fespace,
                                         const std::vector<int> &sheet_attributes)
  : mat_op(mat_op), h1_fespace(h1_fespace), nd_fespace(nd_fespace)
{
  // Check that boundary attributes have been specified correctly.
  const auto &mesh = *h1_fespace.GetParMesh();
  int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  mfem::Array<int> bdr_attr_marker;
  if (!postpro.flux.empty() || !postpro.dielectric.empty() || !postpro.conductor.empty() ||
      !postpro.farfield.empty())
  {
    bdr_attr_marker.SetSize(bdr_attr_max);
    bdr_attr_marker = 0;
    for (auto attr : mesh.bdr_attributes)
    {
      bdr_attr_marker[attr - 1] = 1;
    }
  }

  // Surface flux postprocessing.
  for (const auto &[idx, data] : postpro.flux)
  {
    MFEM_VERIFY(problem_type != ProblemType::ELECTROSTATIC ||
                    data.type == SurfaceFlux::ELECTRIC,
                "Magnetic field or power surface flux postprocessing are not available "
                "for electrostatic problems!");
    MFEM_VERIFY(problem_type != ProblemType::MAGNETOSTATIC ||
                    data.type == SurfaceFlux::MAGNETIC,
                "Electric field or power surface flux postprocessing are not available "
                "for magnetostatic problems!");
    flux_surfs.try_emplace(idx, data, *h1_fespace.GetParMesh(), bdr_attr_marker);
  }

  // Interface dielectric postprocessing.
  MFEM_VERIFY(postpro.dielectric.empty() || problem_type != ProblemType::MAGNETOSTATIC,
              "Interface dielectric loss postprocessing is not available for "
              "magnetostatic problems!");
  for (const auto &[idx, data] : postpro.dielectric)
  {
    auto &surf = eps_surfs.try_emplace(idx, data, *h1_fespace.GetParMesh(), bdr_attr_marker)
                     .first->second;
    surf.sum_sides_marker = mesh::AttrToMarker(bdr_attr_max, sheet_attributes, true);
  }

  // Conductor surface loss postprocessing (requires the magnetic field and the stored
  // energy of a time-harmonic solution, see IoData::CheckConfiguration).
  if (problem_type == ProblemType::EIGENMODE || problem_type == ProblemType::DRIVEN)
  {
    for (const auto &[idx, data] : postpro.conductor)
    {
      cond_surfs.try_emplace(idx, data, bdr_attr_marker);
    }
  }

  // FarField postprocessing.
  MFEM_VERIFY(postpro.farfield.empty() || problem_type == ProblemType::DRIVEN ||
                  problem_type == ProblemType::EIGENMODE,
              "Far-field extraction is only available for driven and eigenmode problems!");

  // Check the materials on the far-field surface. The Stratton-Chu integrand assumes an
  // isotropic medium, and on an interior surface it uses the medium of the traced side for
  // both sides, which must then be the same (same speed of light, and the same material if
  // its permittivity depends on frequency). Both sides of each
  // boundary element are checked, including face neighbor elements on parallel interfaces,
  // and the result is combined across processes so that all of them fail consistently.
  if (!postpro.farfield.empty())
  {
    const auto &mesh = *nd_fespace.GetParMesh();
    const int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
    const int attr_max = mesh.attributes.Size() ? mesh.attributes.Max() : 0;
    mfem::Array<int> farfield_marker =
        mesh::AttrToMarker(bdr_attr_max, postpro.farfield.attributes);
    // A process only has the materials of its elements and face neighbor elements: check
    // them there, and reduce the result.
    mfem::Array<int> anisotropic(attr_max);
    anisotropic = 0;
    int mismatch[2] = {attr_max + 1, attr_max + 1};
    mfem::FaceElementTransformations FET;
    mfem::IsoparametricTransformation T1, T2;
    for (int i = 0; i < mesh.GetNBE(); i++)
    {
      if (!farfield_marker[mesh.GetBdrAttribute(i) - 1])
      {
        continue;
      }
      BdrGridFunctionCoefficient::GetBdrElementNeighborTransformations(i, mesh, FET, T1,
                                                                       T2);
      const int attr1 = FET.Elem1->Attribute;
      anisotropic[attr1 - 1] = !mat_op.IsIsotropic(attr1);
      if (FET.Elem2)
      {
        const int attr2 = FET.Elem2->Attribute;
        anisotropic[attr2 - 1] = !mat_op.IsIsotropic(attr2);
        // The speed of light is that at ε∞: frequency-dependent materials are the same
        // only as one material, since two models can share ε∞.
        const double c1 = mat_op.GetLightSpeedMax(attr1),
                     c2 = mat_op.GetLightSpeedMax(attr2);
        if (std::abs(c1 - c2) > 1.0e-12 * std::max(c1, c2) ||
            mat_op.GetFrequencyDependentPermittivityModelMaterial(attr1) !=
                mat_op.GetFrequencyDependentPermittivityModelMaterial(attr2))
        {
          // Keep the pair with the smallest attributes, for a deterministic message.
          const auto [a, b] = std::minmax(attr1, attr2);
          if (a < mismatch[0] || (a == mismatch[0] && b < mismatch[1]))
          {
            mismatch[0] = a;
            mismatch[1] = b;
          }
        }
      }
    }
    Mpi::GlobalMax(attr_max, anisotropic.HostReadWrite(), mesh.GetComm());
    {
      // Global pair with the smallest attributes: the smallest first attribute, then the
      // smallest second attribute among the processes which have it.
      const int a_loc = mismatch[0];
      Mpi::GlobalMin(1, &mismatch[0], mesh.GetComm());
      if (a_loc != mismatch[0])
      {
        mismatch[1] = attr_max + 1;
      }
      Mpi::GlobalMin(1, &mismatch[1], mesh.GetComm());
    }
    for (int attr = 1; attr <= attr_max; attr++)
    {
      MFEM_VERIFY(!anisotropic[attr - 1],
                  "FarField requires isotropic materials, but attribute " +
                      std::to_string(attr) + " is not.");
    }
    MFEM_VERIFY(mismatch[0] > attr_max,
                "FarField requires the same material on both sides of an interior surface, "
                "but attributes " +
                    std::to_string(mismatch[0]) + " and " + std::to_string(mismatch[1]) +
                    " have a different speed of light or frequency-dependent "
                    "permittivity.");
  }

  farfield = FarFieldData(postpro.farfield, *nd_fespace.GetParMesh(), bdr_attr_marker);
  if (!farfield.attr_list.IsEmpty())
  {
    for (const auto &[m, attrs] :
         mat_op.SplitCeedBdrAttributesByFrequencyDependentPermittivity(farfield.attr_list)
             .materials)
    {
      farfield_models.push_back(m);
    }
  }
}

SurfacePostOperator::SurfacePostOperator(const IoData &iodata,
                                         const MaterialOperator &mat_op,
                                         mfem::ParFiniteElementSpace &h1_fespace,
                                         mfem::ParFiniteElementSpace &nd_fespace)
  : SurfacePostOperator(iodata.boundaries.postpro, iodata.problem.type, mat_op, h1_fespace,
                        nd_fespace, iodata.boundaries.GetSheetAttributes())
{
  for (const auto &msg : CheckConductorLossModels(iodata.boundaries))
  {
    Mpi::Warning("{}\n", msg);
  }
}

std::complex<double> SurfacePostOperator::GetSurfaceFlux(int idx, const GridFunction *E,
                                                         const GridFunction *B,
                                                         double omega) const
{
  // For complex-valued fields, output the separate real and imaginary parts for the time-
  // harmonic quantity. For power flux (Poynting vector), output only the stationary real
  // part, time-averaged for complex peak phasors. For the electric flux of a
  // complex field in a lossy dielectric, D = ε E with the complex permittivity
  // ε = Re{ε} + i Im{ε} (Im{ε} = -Re{ε} tan δ): the Im{ε}-weighted flux F'' of the same
  // field adds as Φ = F'(E) + i F''(E), i.e. Φ_r = F'(E_r) - F''(E_i), Φ_i = F'(E_i) +
  // F''(E_r). A frequency-dependent material uses its complete permittivity ε(iω) at the
  // frequency ω of the fields, including the loss of its model. A user conductivity is a
  // free current, not part of D.
  auto it = flux_surfs.find(idx);
  MFEM_VERIFY(it != flux_surfs.end(),
              "Unknown surface flux postprocessing index requested!");
  const bool has_imag = (E) ? E->HasImag() : B->HasImag();
  const bool complex_permittivity =
      (it->second.type == SurfaceFlux::ELECTRIC && has_imag &&
       (mat_op.HasLossTangent() || mat_op.HasFrequencyDependentPermittivity()));
  const bool frequency_dependent = (it->second.type == SurfaceFlux::ELECTRIC &&
                                    mat_op.HasFrequencyDependentPermittivity());
  const double power_weight = (it->second.type == SurfaceFlux::POWER)
                                  ? electromagnetics::TimeAverageWeight(has_imag)
                                  : 1.0;
  const auto &mesh = *h1_fespace.GetParMesh();
  int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  mfem::Array<int> attr_marker = mesh::AttrToMarker(bdr_attr_max, it->second.attr_list);

  // Use the libCEED surface functional path when supported, avoiding per-call
  // boundary LinearForm assembly in the legacy coefficient path.
  auto &func = flux_funcs[idx];
  if (!func)
  {
    func = std::make_unique<SurfaceFunctional>(
        mat_op.GetMesh(), attr_marker, E ? E->ParFESpace() : nullptr,
        B ? B->ParFESpace() : nullptr, mat_op, it->second.type, it->second.two_sided,
        it->second.center);
  }
  if (func && func->IsValid())
  {
    std::complex<double> flux = func->EvalFlux(E, B, omega);
    if (complex_permittivity)
    {
      auto &func_imag = flux_funcs_imag[idx];
      if (!func_imag)
      {
        func_imag = std::make_unique<SurfaceFunctional>(
            mat_op.GetMesh(), attr_marker, E->ParFESpace(), nullptr, mat_op,
            it->second.type, it->second.two_sided, it->second.center,
            /*imag_permittivity*/ true);
      }
      MFEM_VERIFY(func_imag && func_imag->IsValid(),
                  "libCEED postprocessing was expected for the lossy electric surface "
                  "flux, but SurfaceFunctional could not assemble!");
      flux += 1i * func_imag->EvalFlux(E, B, omega);
    }
    return power_weight * flux;
  }
  if (IsSupportedSurfaceFluxDimension(mesh))
  {
    RequireCeedSurfaceFunctional(func.get(), "3D surface flux");
  }

  // The legacy path evaluates the same permittivity tables as the libCEED functionals.
  mfem::DenseTensor eps_real, eps_imag;
  if (frequency_dependent)
  {
    MFEM_VERIFY(omega > 0.0, "The electric flux of a frequency-dependent material requires "
                             "a positive frequency!");
    eps_real = mat_op.EvaluatePermittivityReal(omega);
    eps_imag = mat_op.EvaluatePermittivityImag(omega);
  }
  else
  {
    eps_real = mat_op.GetPermittivityReal();
    eps_imag = mat_op.GetPermittivityImag();
  }
  auto Integrate = [&](const mfem::ParGridFunction *Ei, const mfem::ParGridFunction *Bi,
                       bool imag_permittivity)
  {
    auto f = it->second.GetCoefficient(Ei, Bi, mat_op,
                                       imag_permittivity ? &eps_imag : &eps_real);
    return GetLocalSurfaceIntegral(*f, attr_marker);
  };
  std::complex<double> dot(
      Integrate(E ? &E->Real() : nullptr, B ? &B->Real() : nullptr, false), 0.0);
  if (has_imag)
  {
    double doti = Integrate(E ? &E->Imag() : nullptr, B ? &B->Imag() : nullptr, false);
    if (it->second.type == SurfaceFlux::POWER)
    {
      dot += doti;
    }
    else
    {
      dot.imag(doti);
    }
    if (complex_permittivity)
    {
      dot += 1i * std::complex<double>(Integrate(&E->Real(), nullptr, true),
                                       Integrate(&E->Imag(), nullptr, true));
    }
  }
  Mpi::GlobalSum(1, &dot, (E) ? E->GetComm() : B->GetComm());
  return power_weight * dot;
}

double SurfacePostOperator::GetInterfaceLossTangent(int idx) const
{
  auto it = eps_surfs.find(idx);
  MFEM_VERIFY(it != eps_surfs.end(),
              "Unknown interface dielectric postprocessing index requested!");
  return it->second.tandelta;
}

double SurfacePostOperator::GetInterfaceElectricFieldEnergy(int idx, const GridFunction &E,
                                                            double omega) const
{
  // The interface energy integrands are 1/2 t ε |E|² (and variants); for complex peak
  // phasors the reported energy is the time average over one period.
  auto it = eps_surfs.find(idx);
  MFEM_VERIFY(it != eps_surfs.end(),
              "Unknown interface dielectric postprocessing index requested!");
  const double weight = electromagnetics::TimeAverageWeight(E.HasImag());
  const auto &mesh = *h1_fespace.GetParMesh();
  int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  mfem::Array<int> attr_marker = mesh::AttrToMarker(bdr_attr_max, it->second.attr_list);

  // Use the libCEED surface functional path when supported, avoiding per-call
  // boundary LinearForm assembly in the legacy coefficient path.
  auto &func = eps_funcs[idx];
  if (!func)
  {
    func = std::make_unique<SurfaceFunctional>(
        mat_op.GetMesh(), attr_marker, *E.ParFESpace(), mat_op, it->second.type,
        it->second.t, it->second.epsilon, &it->second.sum_sides_marker);
  }
  if (func && func->IsValid())
  {
    return weight * func->Eval(E, omega);
  }
  if (IsSupportedSurfaceFunctionalDimension(mesh))
  {
    RequireCeedSurfaceFunctional(func.get(), "interface dielectric postprocessing");
  }

  // A frequency-dependent substrate of an MS interface uses |D_n| = |ε(iω)| |E_n|.
  std::optional<mfem::DenseTensor> epsilon_s;
  if (it->second.type == InterfaceDielectric::MS &&
      mat_op.HasFrequencyDependentPermittivity())
  {
    epsilon_s = MetalSubstratePermittivity(mat_op, omega);
  }
  auto f = it->second.GetCoefficient(E, mat_op, epsilon_s ? &*epsilon_s : nullptr);
  double dot = GetLocalSurfaceIntegral(*f, attr_marker);
  Mpi::GlobalSum(1, &dot, E.GetComm());
  return weight * dot;
}

InterfaceDielectricSides SurfacePostOperator::GetInterfaceBdrElementSides(
    const InterfaceDielectricData &data, int i, mfem::FaceElementTransformations &FET,
    mfem::IsoparametricTransformation &T1, mfem::IsoparametricTransformation &T2) const
{
  const auto &mesh = *nd_fespace.GetParMesh();
  BdrGridFunctionCoefficient::GetBdrElementNeighborTransformations(i, mesh, FET, T1, T2);
  const int attr = mesh.GetBdrAttribute(i);
  const bool has_elem2 = (FET.Elem2 != nullptr);
  return GetInterfaceDielectricSides(
      data.type, mat_op, FET.Elem1->Attribute, has_elem2 ? FET.Elem2->Attribute : 0,
      has_elem2 && attr <= data.sum_sides_marker.Size() && data.sum_sides_marker[attr - 1]);
}

std::vector<SurfacePostOperator::InterfaceAmplitudeMap>
SurfacePostOperator::GetInterfaceAmplitudeMaps(const InterfaceDielectricData &data,
                                               const std::vector<int> &bdr_elems,
                                               int &num_amplitudes) const
{
  // Linear amplitudes of the interface dielectric energy: at every quadrature point, the
  // energy density of the field E is a sum of squares of linear functions of E, so with the
  // quadrature weight folded in, U(E, E) = Σ_q |P_q E_q|² for small projections P_q. The
  // quadrature rule, the evaluation sides, and the integrands follow the interface energy
  // functional (see SurfaceFunctional and InterfaceDielectricCoefficient):
  //   DEFAULT: 1/2 t ε |E|²,   MA: 1/2 t/ε |n⋅E|²,   MS: 1/2 t/ε |n⋅(ε_S E)|²,
  //   SA:      1/2 t ε |E_t|² + 1/2 t/ε |n⋅E|²,
  // with E from one side of an interior boundary, or the average of both sides when both
  // qualify, or the energies of both sides summed on boundaries separating the fields on
  // their two sides (except SA). The MS substrate permittivity ε_S is that of the constant
  // material tables, with the high-frequency permittivity ε∞ of a frequency-dependent
  // substrate (as the mass matrix of the reduced model), where the interface energy at a
  // frequency ω uses |ε(iω)|. For each attached element, the map from its dofs to the
  // amplitudes is P_q (vshape_q)ᵀ T⁻¹ with vshape_q the physical H(curl) shape functions
  // and T the element dof transformation.
  auto &mesh = *nd_fespace.GetParMesh();
  const int sdim = mesh.SpaceDimension();
  double s0 = 0.0, s1 = 0.0;
  const int num_amp = InterfaceAmplitudesPerPoint(data.type, sdim);
  switch (data.type)
  {
    case InterfaceDielectric::DEFAULT:
      s0 = 0.5 * data.t * data.epsilon;
      break;
    case InterfaceDielectric::MA:
    case InterfaceDielectric::MS:
      s0 = 0.5 * data.t / data.epsilon;
      break;
    case InterfaceDielectric::SA:
      s0 = 0.5 * data.t * data.epsilon;
      s1 = 0.5 * data.t / data.epsilon;
      break;
  }
  MFEM_VERIFY(s0 >= 0.0 && s1 >= 0.0,
              "Interface dielectric energy matrices require a nonnegative thickness and "
              "permittivity!");

  // At most two maps per boundary element, reserved: the moves of mfem::Array and
  // mfem::DenseMatrix are not noexcept, so that a reallocation would copy the maps.
  std::vector<InterfaceAmplitudeMap> maps;
  maps.reserve(2 * bdr_elems.size());
  num_amplitudes = 0;
  mfem::FaceElementTransformations FET;
  mfem::IsoparametricTransformation T1, T2, Tb;
  mfem::DenseMatrix vshape, P(num_amp, sdim), PV;
  mfem::Vector normal(sdim);
  for (int i : bdr_elems)
  {
    // Evaluation sides, selected once per boundary element from the attached element
    // attributes (GetInterfaceDielectricSides): side 0 = FET.Elem1 or FET.Elem2, and
    // optionally side 1 = FET.Elem2.
    const auto sides = GetInterfaceBdrElementSides(data, i, FET, T1, T2);
    if (!sides.first)
    {
      continue;  // Neither side qualifies: no contribution
    }
    const std::array<int, 2> side_elem = {sides.first, sides.second ? sides.second : -1};
    const bool two_sided = (sides.second > 0);
    const bool sum_sides = sides.sum;
    const int num_sides = two_sided ? 2 : 1;
    const int amp_per_point = sum_sides ? 2 * num_amp : num_amp;
    const double side_scale = (two_sided && !sum_sides) ? 0.5 : 1.0;  // Averaged sides

    const auto bdr_geom = mesh.GetBdrElementGeometry(i);
    const auto &ir =
        mfem::IntRules.Get(bdr_geom, fem::DefaultIntegrationOrder::Get(mesh, bdr_geom));
    const int nq = ir.GetNPoints();
    std::array<InterfaceAmplitudeMap *, 2> side_map = {nullptr, nullptr};
    std::array<const mfem::FiniteElement *, 2> side_fe = {nullptr, nullptr};
    std::array<mfem::DofTransformation, 2> side_doftrans;
    std::array<int, 2> side_attr = {0, 0};
    for (int s = 0; s < num_sides; s++)
    {
      // The maps of averaged sides add to the same amplitudes, and those of summed sides
      // to their own: the amplitudes of side 0 at all quadrature points, then those of side
      // 1.
      auto &map = maps.emplace_back();
      const int elem = (side_elem[s] == 1) ? FET.Elem1No : FET.Elem2No;
      map.ghost = (elem >= mesh.GetNE());
      map.offset = num_amplitudes + ((sum_sides && s == 1) ? nq * num_amp : 0);
      if (map.ghost)
      {
        nd_fespace.GetFaceNbrElementVDofs(elem - mesh.GetNE(), map.vdofs, side_doftrans[s]);
        side_fe[s] = nd_fespace.GetFaceNbrFE(elem - mesh.GetNE());
      }
      else
      {
        nd_fespace.GetElementVDofs(elem, map.vdofs, side_doftrans[s]);
        side_fe[s] = nd_fespace.GetFE(elem);
      }
      side_attr[s] = (side_elem[s] == 1) ? FET.Elem1->Attribute : FET.Elem2->Attribute;
      map.A.SetSize(nq * num_amp, side_fe[s]->GetDof());
      map.A = 0.0;
    }
    for (int s = 0; s < num_sides; s++)
    {
      side_map[s] = &maps[maps.size() - num_sides + s];
    }

    for (int q = 0; q < nq; q++)
    {
      const auto &ip = ir.IntPoint(q);
      mesh.GetBdrElementTransformation(i, &Tb);
      Tb.SetIntPoint(&ip);
      const double w = ip.weight * Tb.Weight();
      mfem::CalcOrtho(Tb.Jacobian(), normal);
      normal /= normal.Norml2();
      BdrGridFunctionCoefficient::GetBdrElementNeighborTransformations(i, mesh, FET, T1, T2,
                                                                       &ip);
      for (int s = 0; s < num_sides; s++)
      {
        // Amplitude projection P (num_amp × sdim) for this side, including the square root
        // of the weighted integrand scale and the averaging factor. MS uses the substrate
        // permittivity of the evaluated side when the side energies are summed, and that of
        // side 0 for the averaged field, as the energy functional.
        const double r0 = side_scale * std::sqrt(w * s0);
        P = 0.0;
        switch (data.type)
        {
          case InterfaceDielectric::DEFAULT:
            for (int d = 0; d < sdim; d++)
            {
              P(d, d) = r0;
            }
            break;
          case InterfaceDielectric::MA:
            for (int d = 0; d < sdim; d++)
            {
              P(0, d) = r0 * normal(d);
            }
            break;
          case InterfaceDielectric::MS:
            {
              const auto eps = mat_op.GetPermittivityReal(side_attr[sum_sides ? s : 0]);
              for (int d = 0; d < sdim; d++)
              {
                double c = 0.0;
                for (int k = 0; k < sdim; k++)
                {
                  c += normal(k) * eps(k, d);
                }
                P(0, d) = r0 * c;
              }
            }
            break;
          case InterfaceDielectric::SA:
            {
              const double r1 = side_scale * std::sqrt(w * s1);
              for (int d = 0; d < sdim; d++)
              {
                for (int k = 0; k < sdim; k++)
                {
                  P(d, k) = r0 * ((d == k ? 1.0 : 0.0) - normal(d) * normal(k));
                }
                P(sdim, d) = r1 * normal(d);
              }
            }
            break;
        }

        // Rows of this point in the map of this side: P vshapeᵀ.
        auto &T = (side_elem[s] == 1) ? *FET.Elem1 : *FET.Elem2;
        vshape.SetSize(side_fe[s]->GetDof(), sdim);
        side_fe[s]->CalcVShape(T, vshape);
        PV.SetSize(num_amp, side_fe[s]->GetDof());
        mfem::MultABt(P, vshape, PV);
        const int row0 = q * num_amp;
        for (int j = 0; j < PV.Width(); j++)
        {
          for (int r = 0; r < num_amp; r++)
          {
            side_map[s]->A(row0 + r, j) = PV(r, j);
          }
        }
      }
    }

    // Fold the element dof transformations into the maps, A ← A T⁻¹, so that they apply to
    // the element dofs gathered from the grid function (see GridFunction::GetVectorValue).
    for (int s = 0; s < num_sides; s++)
    {
      if (side_doftrans[s].IsIdentity())
      {
        continue;
      }
      auto &A = side_map[s]->A;
      const int ndof = A.Width();
      mfem::DenseMatrix Tinv(ndof);
      mfem::Vector col(ndof);
      for (int j = 0; j < ndof; j++)
      {
        col = 0.0;
        col(j) = 1.0;
        side_doftrans[s].InvTransformPrimal(col);
        Tinv.SetCol(j, col);
      }
      mfem::DenseMatrix ATinv(A.Height(), ndof);
      mfem::Mult(A, Tinv, ATinv);
      A = ATinv;
    }
    num_amplitudes += nq * amp_per_point;
  }
  return maps;
}

std::map<int, Eigen::MatrixXd> SurfacePostOperator::GetInterfaceElectricFieldEnergyMatrices(
    int num_fields, const std::function<mfem::ParGridFunction &(int)> &field,
    std::size_t memory_budget) const
{
  // Evaluate each field into its amplitudes at the quadrature points of the interfaces (one
  // column of A per field) and accumulate B = Aᵀ A, reduced over the processes. The
  // amplitudes of all fields, and the maps to them from the element dofs, are stored at
  // once, so to bound their memory the interface boundary elements are split into passes,
  // each of which evaluates all fields again (every process runs the same number of passes,
  // as evaluating a field is collective).
  std::map<int, Eigen::MatrixXd> energy;
  if (eps_surfs.empty() || num_fields <= 0)
  {
    return energy;
  }
  BlockTimer bt(Timer::POSTPRO);
  auto &mesh = *nd_fespace.GetParMesh();
  mesh.ExchangeFaceNbrData();
  nd_fespace.ExchangeFaceNbrData();
  const int sdim = mesh.SpaceDimension();
  const int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;

  // Split the boundary elements of the interfaces into passes of at most memory_budget
  // bytes, but for a single boundary element: a boundary element with r rows of amplitudes
  // per side (its quadrature points times the amplitudes per point), and d dofs of its
  // evaluated sides, stores r n values of A for n fields, or 2 r n when the energies of its
  // sides are summed, r d values of its maps, and d dof indices.
  std::vector<std::map<int, std::vector<int>>> passes(1);
  std::size_t pass_bytes = 0;
  mfem::FaceElementTransformations FET;
  mfem::IsoparametricTransformation T1, T2;
  for (const auto &[idx, data] : eps_surfs)
  {
    energy.emplace(idx, Eigen::MatrixXd::Zero(num_fields, num_fields));
    const mfem::Array<int> attr_marker = mesh::AttrToMarker(bdr_attr_max, data.attr_list);
    const int num_amp = InterfaceAmplitudesPerPoint(data.type, sdim);
    for (int i = 0; i < mesh.GetNBE(); i++)
    {
      if (!attr_marker[mesh.GetBdrAttribute(i) - 1])
      {
        continue;
      }
      const auto sides = GetInterfaceBdrElementSides(data, i, FET, T1, T2);
      if (!sides.first)
      {
        continue;  // Neither side qualifies: no contribution
      }
      std::size_t num_dofs = 0;
      for (int side : {sides.first, sides.second})
      {
        if (side > 0)
        {
          const int elem = (side == 1) ? FET.Elem1No : FET.Elem2No;
          num_dofs += (elem >= mesh.GetNE())
                          ? nd_fespace.GetFaceNbrFE(elem - mesh.GetNE())->GetDof()
                          : nd_fespace.GetFE(elem)->GetDof();
        }
      }
      const auto bdr_geom = mesh.GetBdrElementGeometry(i);
      const std::size_t rows =
          static_cast<std::size_t>(
              mfem::IntRules
                  .Get(bdr_geom, fem::DefaultIntegrationOrder::Get(mesh, bdr_geom))
                  .GetNPoints()) *
          num_amp;
      const std::size_t bytes =
          sizeof(double) * rows *
              ((sides.sum ? 2 : 1) * static_cast<std::size_t>(num_fields) + num_dofs) +
          sizeof(int) * num_dofs;
      if (pass_bytes > 0 && pass_bytes + bytes > memory_budget)
      {
        passes.emplace_back();
        pass_bytes = 0;
      }
      passes.back()[idx].push_back(i);
      pass_bytes += bytes;
    }
  }
  int num_passes = static_cast<int>(passes.size());
  Mpi::GlobalMax(1, &num_passes, nd_fespace.GetComm());
  passes.resize(num_passes);

  mfem::Vector x_e;
  for (const auto &pass : passes)
  {
    struct Interface
    {
      std::vector<InterfaceAmplitudeMap> maps;
      Eigen::MatrixXd A;
    };
    std::map<int, Interface> interfaces;
    for (const auto &[idx, bdr_elems] : pass)
    {
      auto &interface = interfaces[idx];
      int num_amplitudes = 0;
      interface.maps =
          GetInterfaceAmplitudeMaps(eps_surfs.at(idx), bdr_elems, num_amplitudes);
      interface.A = Eigen::MatrixXd::Zero(num_amplitudes, num_fields);
    }
    for (int k = 0; k < num_fields; k++)
    {
      auto &E = field(k);
      MFEM_VERIFY(E.ParFESpace() == &nd_fespace,
                  "Interface dielectric energy matrices require fields on the H(curl) "
                  "space of the surface postprocessing operator!");
      E.ExchangeFaceNbrData();
      const auto &E_nbr = E.FaceNbrData();
      for (auto &[idx, interface] : interfaces)
      {
        double *a = interface.A.col(k).data();
        for (const auto &map : interface.maps)
        {
          if (map.ghost)
          {
            E_nbr.GetSubVector(map.vdofs, x_e);
          }
          else
          {
            E.GetSubVector(map.vdofs, x_e);
          }
          mfem::Vector a_e(a + map.offset, map.A.Height());
          map.A.AddMult(x_e, a_e);
        }
      }
    }
    for (auto &[idx, interface] : interfaces)
    {
      energy.at(idx).selfadjointView<Eigen::Lower>().rankUpdate(interface.A.transpose());
    }
  }
  for (auto &[idx, B_lower] : energy)
  {
    Eigen::MatrixXd B = B_lower.selfadjointView<Eigen::Lower>();
    Mpi::GlobalSum(num_fields * num_fields, B.data(), nd_fespace.GetComm());
    B_lower = 0.5 * (B + B.transpose());
  }
  return energy;
}

std::vector<std::string>
SurfacePostOperator::CheckConductorLossModels(const config::BoundaryData &boundaries) const
{
  std::vector<std::string> messages;
  if (cond_surfs.empty())
  {
    return messages;
  }

  // Boundary attributes with interior (two-sided) boundary elements, from all processes.
  const auto &mesh = *h1_fespace.GetParMesh();
  const int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  std::vector<int> interior(bdr_attr_max, 0);
  for (int i = 0; i < mesh.GetNBE(); i++)
  {
    const int attr = mesh.GetBdrAttribute(i);
    if (!interior[attr - 1] &&
        mesh.GetFaceInformation(mesh.GetBdrElementFaceIndex(i)).IsInterior())
    {
      interior[attr - 1] = 1;
    }
  }
  Mpi::GlobalSum(bdr_attr_max, interior.data(), mesh.GetComm());
  auto IsInterior = [&](int attr)
  { return attr > 0 && attr <= bdr_attr_max && interior[attr - 1] > 0; };

  // Interior boundaries with a surface impedance which are not cracked are thin films in
  // the simulation: a single tangential electric field on the sheet, with the sheet current
  // given by the jump in the tangential magnetic field.
  std::set<int> impedance_films, conductivity_films;
  auto AddFilms = [&](const auto &bcs, std::set<int> &films)
  {
    for (const auto &data : bcs)
    {
      for (auto attr : data.attributes)
      {
        if (IsInterior(attr) && !boundaries.cracked_attributes.contains(attr))
        {
          films.insert(attr);
        }
      }
    }
  };
  AddFilms(boundaries.impedance, impedance_films);
  AddFilms(boundaries.rational_impedance, impedance_films);
  AddFilms(boundaries.conductivity, conductivity_films);

  for (const auto &[idx, data] : cond_surfs)
  {
    std::vector<int> cracked, impedance, conductivity;
    for (auto attr : data.attr_list)
    {
      if (data.thin_film && boundaries.cracked_attributes.contains(attr))
      {
        cracked.push_back(attr);
      }
      else if (!data.thin_film && impedance_films.contains(attr))
      {
        impedance.push_back(attr);
      }
      else if (!data.thin_film && conductivity_films.contains(attr))
      {
        conductivity.push_back(attr);
      }
    }
    if (!cracked.empty())
    {
      messages.push_back(fmt::format(
          "\"Conductor\" boundary postprocessing index {:d} has \"ThinFilm\": true on "
          "interior boundary attributes along which the mesh is cracked ({}), whose two "
          "faces are independent conductor surfaces in the simulation: \"ThinFilm\" has no "
          "effect for these attributes!",
          idx, fmt::join(cracked, ", ")));
    }
    if (!impedance.empty())
    {
      messages.push_back(fmt::format(
          "\"Conductor\" boundary postprocessing index {:d} models independent conductor "
          "faces (\"ThinFilm\": false) on interior impedance boundary attributes which are "
          "not cracked ({}), which are thin films in the simulation: consider "
          "\"ThinFilm\": true, with \"Rs\" the sheet resistance of the film!",
          idx, fmt::join(impedance, ", ")));
    }
    if (!conductivity.empty())
    {
      messages.push_back(fmt::format(
          "\"Conductor\" boundary postprocessing index {:d} models independent conductor "
          "faces (\"ThinFilm\": false) on interior conductivity boundary attributes which "
          "are not cracked ({}), which share the sheet current equally between their two "
          "faces in the simulation: consider \"ThinFilm\": true, with \"Rs\" half the "
          "surface resistance of the conductor!",
          idx, fmt::join(conductivity, ", ")));
    }
  }
  return messages;
}

double SurfacePostOperator::GetConductorSurfaceResistance(int idx) const
{
  auto it = cond_surfs.find(idx);
  MFEM_VERIFY(it != cond_surfs.end(),
              "Unknown conductor loss postprocessing index requested!");
  return it->second.Rs;
}

double SurfacePostOperator::GetConductorSurfaceCurrentNorm2(int idx, const GridFunction &B,
                                                            double omega) const
{
  // The integrand |n x H|² is the squared magnitude of the surface current density
  // Jₛ = n x H on the conductor surface; for complex peak phasors the reported value is
  // the time average over one period, such that the power dissipated in a surface
  // resistance Rs is Rs times this value.
  auto it = cond_surfs.find(idx);
  MFEM_VERIFY(it != cond_surfs.end(),
              "Unknown conductor loss postprocessing index requested!");
  const double weight = electromagnetics::TimeAverageWeight(B.HasImag());
  const auto &mesh = *h1_fespace.GetParMesh();
  int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  mfem::Array<int> attr_marker = mesh::AttrToMarker(bdr_attr_max, it->second.attr_list);

  // Use the libCEED surface functional path when supported, avoiding per-call
  // boundary LinearForm assembly in the legacy coefficient path.
  auto &func = cond_funcs[idx];
  if (!func)
  {
    func = std::make_unique<SurfaceFunctional>(
        mat_op.GetMesh(), attr_marker, *B.ParFESpace(), mat_op, it->second.thin_film);
  }
  if (func && func->IsValid())
  {
    return weight * func->Eval(B, omega);
  }
  if (IsSupportedSurfaceFunctionalDimension(mesh))
  {
    RequireCeedSurfaceFunctional(func.get(), "conductor loss postprocessing");
  }

  // The integrand is quadratic in the field, so the real and imaginary part contributions
  // of a time-harmonic field add.
  auto Integrate = [&](const mfem::ParGridFunction &Bi)
  {
    RestrictedCoefficient<BdrSurfaceCurrentNorm2Coefficient> f(
        it->second.attr_list, Bi, mat_op, it->second.thin_film);
    return GetLocalSurfaceIntegral(f, attr_marker);
  };
  double dot = Integrate(B.Real());
  if (B.HasImag())
  {
    dot += Integrate(B.Imag());
  }
  Mpi::GlobalSum(1, &dot, B.GetComm());
  return weight * dot;
}

double
SurfacePostOperator::GetLocalSurfaceIntegral(mfem::Coefficient &f,
                                             const mfem::Array<int> &attr_marker) const
{
  // Integrate the coefficient over the boundary attributes making up this surface index.
  mfem::LinearForm s(&h1_fespace);
  s.AddBoundaryIntegrator(new BoundaryLFIntegrator(f),
                          const_cast<mfem::Array<int> &>(attr_marker));
  s.UseFastAssembly(false);
  s.UseDevice(false);
  s.Assemble();
  s.UseDevice(true);
  return linalg::LocalSum(s);
}

std::vector<std::array<std::complex<double>, 3>> SurfacePostOperator::GetFarFieldrE(
    const std::vector<std::pair<double, double>> &theta_phi_pairs, const GridFunction &E,
    const GridFunction &B, std::complex<double> omega) const
{
  if (theta_phi_pairs.empty())
    return {};
  MFEM_VERIFY(nd_fespace.GetParMesh()->SpaceDimension() == 3,
              "Far-field computation is only available for 3D simulations!");
  BlockTimer bt0(Timer::POSTPRO_FARFIELD);

  // Compute target unit vectors from the given theta and phis.
  std::vector<std::array<double, 3>> r_naughts;
  r_naughts.reserve(theta_phi_pairs.size());
  for (const auto &[theta, phi] : theta_phi_pairs)
  {
    r_naughts.emplace_back(std::array<double, 3>{
        std::sin(theta) * std::cos(phi), std::sin(theta) * std::sin(phi), std::cos(theta)});
  }

  const auto &mesh = *nd_fespace.GetParMesh();
  int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  mfem::Array<int> attr_marker = mesh::AttrToMarker(bdr_attr_max, farfield.attr_list);

  // Use the libCEED surface functional path when supported, avoiding per-point host
  // coefficient evaluation in the MFEM path. Observation directions are part of the
  // assembled operator and must therefore invalidate the cached functional when changed.
  const bool use_ceed = E.HasImag() && B.HasImag();
  if (use_ceed && (!farfield_func || farfield_func_dirs != r_naughts))
  {
    farfield_func = std::make_unique<SurfaceFunctional>(
        mat_op.GetMesh(), attr_marker, *E.ParFESpace(), *B.ParFESpace(), mat_op, r_naughts);
    farfield_func_dirs = r_naughts;
  }
  if (use_ceed && farfield_func && farfield_func->IsValid())
  {
    return farfield_func->EvalFarField(E, B, omega);
  }
  if (use_ceed)
  {
    RequireCeedSurfaceFunctional(farfield_func.get(), "3D far-field postprocessing");
  }

  MFEM_VERIFY(!farfield.interior, "Far-field extraction on interior surfaces requires "
                                  "complex-valued fields (libCEED path)!");

  // The wave speed and impedance of the exterior medium: c₀ at Re ε(i Re{ω}) for a
  // frequency-dependent one, as in the libCEED functional.
  const mfem::DenseTensor c0 =
      farfield_models.empty() ? mat_op.GetLightSpeed()
                              : mat_op.EvaluateLightSpeed(omega.real(), farfield_models);

  // Integrate. Each MPI process computes its contribution and we will reduce
  // everything at the end. We make them std::vector<std::array<double, 3>>
  // because we want a very simple memory layout so that we can reduce
  // everything with two MPI calls.
  const auto k_F = mat_op.GetFloquetWaveVector(omega.real());
  std::vector<std::array<double, 3>> integrals_r(theta_phi_pairs.size());
  std::vector<std::array<double, 3>> integrals_i(theta_phi_pairs.size());

  for (int i = 0; i < mesh.GetNBE(); i++)
  {
    if (!attr_marker[mesh.GetBdrAttribute(i) - 1])
      continue;

    auto *T = const_cast<mfem::ParMesh &>(mesh).GetBdrElementTransformation(i);
    const auto *fe = nd_fespace.GetBE(i);
    const auto *ir =
        &mfem::IntRules.Get(fe->GetGeomType(), fem::DefaultIntegrationOrder::Get(*T));

    AddStrattonChuIntegrandAtElement(E, B, mat_op, c0, omega.real(), omega.imag(), k_F,
                                     r_naughts, *T, *ir, integrals_r, integrals_i);
  }

  double *data_r_ptr = integrals_r.data()->data();
  double *data_i_ptr = integrals_i.data()->data();
  std::size_t total_elements = integrals_r.size() * 3;
  Mpi::GlobalSum(total_elements, data_i_ptr, E.GetComm());
  Mpi::GlobalSum(total_elements, data_r_ptr, E.GetComm());

  // Finally, we apply cross product to reduced integrals and package the result
  // in a neatly accessible vector of arrays of complex numbers.
  std::vector<std::array<std::complex<double>, 3>> result(theta_phi_pairs.size());
  StaticVector<3> tmp_r, tmp_i;
  for (std::size_t k = 0; k < theta_phi_pairs.size(); k++)
  {
    linalg::Cross3(r_naughts[k], integrals_r[k], tmp_r);
    linalg::Cross3(r_naughts[k], integrals_i[k], tmp_i);
    for (std::size_t d = 0; d < 3; d++)
    {
      result[k][d] = std::complex<double>{tmp_r[d], tmp_i[d]};
    }
  }
  return result;
}

}  // namespace palace
