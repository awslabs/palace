// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "lumpedportoperator.hpp"

#include <numbers>
#include <set>
#include <fmt/ranges.h>
#include "fem/bilinearform.hpp"
#include "fem/coefficient.hpp"
#include "fem/fespace.hpp"
#include "fem/gridfunction.hpp"
#include "fem/integrator.hpp"
#include "linalg/vector.hpp"
#include "models/materialoperator.hpp"
#include "models/portexcitations.hpp"
#include "utils/communication.hpp"
#include "utils/constants.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"

namespace palace
{

using namespace std::complex_literals;

namespace
{

// The real or imaginary part of c exp(i k·x) times a mode coefficient.
class FloquetModeCoefficient : public mfem::VectorCoefficient
{
private:
  const std::unique_ptr<mfem::VectorCoefficient> mode;
  const mfem::Vector k;
  const std::complex<double> c;
  const bool imag;

public:
  FloquetModeCoefficient(std::unique_ptr<mfem::VectorCoefficient> &&mode,
                         const mfem::Vector &k, std::complex<double> c, bool imag)
    : mfem::VectorCoefficient(k.Size()), mode(std::move(mode)), k(k), c(c), imag(imag)
  {
  }

  void Eval(mfem::Vector &V, mfem::ElementTransformation &T,
            const mfem::IntegrationPoint &ip) override
  {
    double x_data[3];
    mfem::Vector x(x_data, vdim);
    T.Transform(ip, x);
    mode->Eval(V, T, ip);
    const auto phase = c * std::polar(1.0, k * x);
    V *= imag ? phase.imag() : phase.real();
  }
};

}  // namespace

LumpedPortData::LumpedPortData(const config::LumpedPortData &data,
                               const MaterialOperator &mat_op, const mfem::ParMesh &mesh)
  : mat_op(mat_op), excitation(data.excitation), active(data.active),
    include_in_synthesis(data.include_in_synthesis),
    synthesis_anchor(data.synthesis_anchor),
    excitation_weight(ExcitationWeight(data.excitation_amplitude, data.excitation_phase))
{
  // Check inputs. Only one of the circuit or per square properties should be specified
  // for the port boundary.
  bool has_circ = (std::abs(data.R) + std::abs(data.L) + std::abs(data.C) > 0.0);
  bool has_surf = (std::abs(data.Rs) + std::abs(data.Ls) + std::abs(data.Cs) > 0.0);
  MFEM_VERIFY(has_circ || has_surf,
              "Lumped port boundary has no R/L/C or Rs/Ls/Cs defined, needs "
              "at least one!");
  MFEM_VERIFY(!(has_circ && has_surf),
              "Lumped port boundary has both R/L/C and Rs/Ls/Cs defined, "
              "should only use one!");

  if (HasExcitation())
  {
    if (has_circ)
    {
      MFEM_VERIFY(data.R >= 0.0, "Excited lumped port must have non-negative resistance!");
      MFEM_VERIFY(data.L >= 0.0 && data.C >= 0.0,
                  "Excited lumped port must have non-negative inductance and capacitance!");
    }
    else
    {
      MFEM_VERIFY(data.Rs >= 0.0, "Excited lumped port must have non-negative resistance!");
      MFEM_VERIFY(data.Ls >= 0.0 && data.Cs >= 0.0,
                  "Excited lumped port must have non-negative inductance and capacitance!");
    }
  }

  // Construct the port elements allowing for a possible multielement lumped port.
  for (const auto &elem : data.elements)
  {
    mfem::Array<int> attr_list;
    attr_list.Append(elem.attributes.data(), elem.attributes.size());
    switch (elem.coordinate_system)
    {
      case CoordinateSystem::CYLINDRICAL:
        elems.push_back(
            std::make_unique<CoaxialElementData>(elem.direction, attr_list, mesh));
        break;
      case CoordinateSystem::CARTESIAN:
        elems.push_back(
            std::make_unique<UniformElementData>(elem.direction, attr_list, mesh));
        break;
    }
  }

  // Populate the property data for the lumped port.
  if (std::abs(data.Rs) + std::abs(data.Ls) + std::abs(data.Cs) == 0.0)
  {
    R = data.R;
    L = data.L;
    C = data.C;
  }
  else
  {
    // If defined by surface properties, need to compute circuit properties for the
    // multielement port.
    double ooR = 0.0, ooL = 0.0;
    R = L = C = 0.0;
    for (const auto &elem : elems)
    {
      const double sq = elem->GetGeometryWidth() / elem->GetGeometryLength();
      if (std::abs(data.Rs) > 0.0)
      {
        ooR += sq / data.Rs;
      }
      if (std::abs(data.Ls) > 0.0)
      {
        ooL += sq / data.Ls;
      }
      if (std::abs(data.Cs) > 0.0)
      {
        C += sq * data.Cs;
      }
    }
    if (std::abs(ooR) > 0.0)
    {
      R = 1.0 / ooR;
    }
    if (std::abs(ooL) > 0.0)
    {
      L = 1.0 / ooL;
    }
  }
}

std::complex<double>
LumpedPortData::GetCharacteristicImpedance(double omega,
                                           LumpedPortData::Branch branch) const
{
  MFEM_VERIFY((L == 0.0 && C == 0.0) || branch == Branch::R || omega > 0.0,
              "Lumped port with nonzero reactance requires frequency in order to define "
              "characteristic impedance!");
  std::complex<double> Y = 0.0;
  if (std::abs(R) > 0.0 && (branch == Branch::TOTAL || branch == Branch::R))
  {
    Y += 1.0 / R;
  }
  if (std::abs(L) > 0.0 && (branch == Branch::TOTAL || branch == Branch::L))
  {
    Y += 1.0 / (1i * omega * L);
  }
  if (std::abs(C) > 0.0 && (branch == Branch::TOTAL || branch == Branch::C))
  {
    Y += 1i * omega * C;
  }
  MFEM_VERIFY(std::abs(Y) > 0.0,
              "Characteristic impedance requested for lumped port with zero admittance!")
  return 1.0 / Y;
}

double LumpedPortData::GetExcitationPower() const
{
  // The lumped port excitation is normalized to unit physical incident power over the full
  // port: 1/2 ∫ (E_inc x H_inc⋆) ⋅ n dS = 1 for a time-harmonic excitation (peak phasors),
  // ∫ (E_inc x H_inc) ⋅ n dS = 1 for a time domain one. This is the unit-normalized power,
  // without the excitation weight.
  return HasExcitation() ? 1.0 : 0.0;
}

double LumpedPortData::GetExcitationVoltage(bool time_harmonic) const
{
  // This is the unit-normalized incident voltage, without the excitation weight. Incident
  // voltage should be the same across all elements of an excited lumped port.
  // Reference the same real resistance used to normalize the incident drive
  // (GetExcitationRefResistance: R for a resistive port, the unit reference for a purely
  // reactive R == 0 port), so the reported V_inc is consistent with the assembled drive
  // and nonzero for a reactive excitation. The amplitude factor matches
  // AddExcitationBdrCoefficients: sqrt(2) for a unit time-averaged incident power.
  if (HasExcitation())
  {
    double V_inc = 0.0;
    for (const auto &elem : elems)
    {
      const double Rs = GetExcitationRefResistance() * GetToSquare(*elem);
      const double E_inc = std::sqrt(
          Rs / (elem->GetGeometryWidth() * elem->GetGeometryLength() * elems.size()));
      V_inc += E_inc * elem->GetGeometryLength() / elems.size();
    }
    return electromagnetics::UnitPowerAmplitude(time_harmonic) * V_inc;
  }
  else
  {
    return 0.0;
  }
}

double LumpedPortData::GetExcitationCurrent(bool time_harmonic) const
{
  // The incident current follows from the unit incident power and the incident voltage:
  // 1/2 V_inc I_inc = P_inc for time-harmonic peak amplitudes, V_inc I_inc = P_inc
  // otherwise.
  const double V_inc = GetExcitationVoltage(time_harmonic);
  return (V_inc > 0.0) ? GetExcitationPower() /
                             (electromagnetics::TimeAverageWeight(time_harmonic) * V_inc)
                       : 0.0;
}

std::complex<double> LumpedPortData::GetIncidentCurrent(bool time_harmonic) const
{
  // The weighted incident current is a I_inc,0, with the unit-power incident current
  // I_inc,0 = GetExcitationCurrent(time_harmonic).
  if (!HasExcitation())
  {
    return 0.0;
  }
  return GetExcitationWeight() * GetExcitationCurrent(time_harmonic);
}

double LumpedPortData::GetReferenceVoltage() const
{
  return electromagnetics::UnitPowerAmplitude(true) *
         std::sqrt(GetExcitationRefResistance());
}

SurfaceModeCoefficient LumpedPortData::GetModeCoefficient(const LumpedElementData &elem,
                                                          double coeff) const
{
  SurfaceModeCoefficient mode;
  mode.attr_list = elem.GetAttrList();
  mode.scale = coeff;
  if (const auto *uniform = dynamic_cast<const UniformElementData *>(&elem))
  {
    mode.type = SurfaceModeCoefficient::Type::UNIFORM;
    const auto &dir = uniform->GetDirection();
    for (int d = 0; d < 3; d++)
    {
      mode.direction[d] = (d < dir.Size()) ? dir(d) : 0.0;
    }
  }
  else if (const auto *coax = dynamic_cast<const CoaxialElementData *>(&elem))
  {
    mode.type = SurfaceModeCoefficient::Type::COAXIAL;
    mode.scale *= coax->GetDirection();
    const auto &origin = coax->GetOrigin();
    for (int d = 0; d < 3; d++)
    {
      mode.origin[d] = (d < origin.Size()) ? origin(d) : 0.0;
    }
  }
  else
  {
    MFEM_ABORT("Unknown lumped element type for mode-overlap coefficient!");
  }
  return mode;
}

void LumpedPortData::InitializeLinearForms(mfem::ParFiniteElementSpace &nd_fespace) const
{
  const auto &mesh = *nd_fespace.GetParMesh();
  const bool floquet = floquet_k.Size() > 0;
  mfem::Array<int> attr_marker;
  if (!v || floquet)
  {
    mfem::Array<int> attr_list;
    for (const auto &elem : elems)
    {
      attr_list.Append(elem->GetAttrList());
    }
    int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
    mesh::AttrToMarker(bdr_attr_max, attr_list, attr_marker);
  }

  // The voltage across a port is computed using the electric field solution.
  // We have:
  //             V = ∫ E ⋅ l̂ dl = 1/w ∫ E ⋅ l̂ dS  (for rectangular ports)
  // or,
  //             V = 1/(2π) ∫ E ⋅ r̂ / r dS        (for coaxial ports).
  // We compute the surface integral via an inner product between the linear form with the
  // averaging function as a vector coefficient and the solution expansion coefficients.
  // With a Floquet wave vector, V = (v - i v_imag) ⋅ F with the averaging function times
  // exp(i k·x).
  for (const bool imag : {false, true})
  {
    auto &form = imag ? v_imag : v;
    if (imag ? !floquet : (v && !floquet))
    {
      continue;
    }
    SumVectorCoefficient fb(mesh.SpaceDimension());
    for (const auto &elem : elems)
    {
      auto mode = elem->GetModeCoefficient(1.0 / (elem->GetGeometryWidth() * elems.size()));
      if (floquet)
      {
        mode =
            std::make_unique<FloquetModeCoefficient>(std::move(mode), floquet_k, 1.0, imag);
      }
      fb.AddCoefficient(std::move(mode));
    }
    form = std::make_unique<mfem::LinearForm>(&nd_fespace);
    form->AddBoundaryIntegrator(new VectorFEBoundaryLFIntegrator(fb), attr_marker);
    form->UseFastAssembly(false);
    form->UseDevice(false);
    form->Assemble();
    form->UseDevice(true);
  }
}

std::complex<double> LumpedPortData::GetPower(GridFunction &E, GridFunction &B) const
{
  // Compute port power, (E x H) ⋅ n = E ⋅ (-n x H), integrated over the port surface using
  // the computed E and H = μ⁻¹ B fields, where +n is the direction of propagation (into the
  // domain). The BdrSurfaceCurrentVectorCoefficient computes -n x H for an outward normal,
  // so we multiply by -1. For complex peak phasors, the raw overlap ∫ (E x H⋆) ⋅ n dS is
  // weighted by 1/2 to give the complex time-averaged power.
  MFEM_VERIFY((E.HasImag() && B.HasImag()) || (!E.HasImag() && !B.HasImag()),
              "Mismatch between real- and complex-valued E and B fields in port power "
              "calculation!");
  const double weight = electromagnetics::TimeAverageWeight(E.HasImag());
  auto &nd_fespace = *E.ParFESpace();
  const auto &mesh = *nd_fespace.GetParMesh();

  // Use the libCEED surface functional path when supported, avoiding per-call
  // boundary LinearForm assembly in the legacy coefficient path.
  if (!power_func)
  {
    mfem::Array<int> attr_list;
    for (const auto &elem : elems)
    {
      attr_list.Append(elem->GetAttrList());
    }
    int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
    mfem::Array<int> attr_marker = mesh::AttrToMarker(bdr_attr_max, attr_list);
    mfem::Vector x0(mesh.SpaceDimension());
    x0 = 0.0;
    power_func = std::make_unique<SurfaceFunctional>(
        mat_op.GetMesh(), attr_marker, &nd_fespace, B.ParFESpace(), mat_op,
        SurfaceFlux::POWER, /*two_sided*/ true, x0);
  }
  if (power_func && power_func->IsValid())
  {
    return weight * power_func->EvalComplexPower(E, B);
  }
  if (mesh.Dimension() == 3 && mesh.SpaceDimension() == 3)
  {
    MFEM_VERIFY(power_func && power_func->IsValid(),
                "libCEED lumped-port power postprocessing could not assemble for a "
                "supported 3D port surface!");
  }
  return GetPowerLegacy(E, B);
}

std::complex<double> LumpedPortData::GetPowerLegacy(GridFunction &E, GridFunction &B) const
{
  // MFEM coefficient/linear-form implementation used for unsupported dimensions and as
  // an independent numerical reference in tests. Same physical convention as GetPower.
  MFEM_VERIFY((E.HasImag() && B.HasImag()) || (!E.HasImag() && !B.HasImag()),
              "Mismatch between real- and complex-valued E and B fields in port power "
              "calculation!");
  const bool has_imag = E.HasImag();
  const double weight = electromagnetics::TimeAverageWeight(has_imag);
  auto &nd_fespace = *E.ParFESpace();
  const auto &mesh = *nd_fespace.GetParMesh();

  SumVectorCoefficient fbr(mesh.SpaceDimension()), fbi(mesh.SpaceDimension());
  mfem::Array<int> attr_list;
  for (const auto &elem : elems)
  {
    fbr.AddCoefficient(
        std::make_unique<RestrictedVectorCoefficient<BdrSurfaceCurrentVectorCoefficient>>(
            elem->GetAttrList(), B.Real(), mat_op));
    if (has_imag)
    {
      fbi.AddCoefficient(
          std::make_unique<RestrictedVectorCoefficient<BdrSurfaceCurrentVectorCoefficient>>(
              elem->GetAttrList(), B.Imag(), mat_op));
    }
    attr_list.Append(elem->GetAttrList());
  }
  int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  mfem::Array<int> attr_marker = mesh::AttrToMarker(bdr_attr_max, attr_list);
  std::complex<double> dot;
  {
    mfem::LinearForm pr(&nd_fespace);
    pr.AddBoundaryIntegrator(new VectorFEBoundaryLFIntegrator(fbr), attr_marker);
    pr.UseFastAssembly(false);
    pr.UseDevice(false);
    pr.Assemble();
    pr.UseDevice(true);
    dot = -(pr * E.Real()) + (has_imag ? -1i * (pr * E.Imag()) : 0.0);
  }
  if (has_imag)
  {
    mfem::LinearForm pi(&nd_fespace);
    pi.AddBoundaryIntegrator(new VectorFEBoundaryLFIntegrator(fbi), attr_marker);
    pi.UseFastAssembly(false);
    pi.UseDevice(false);
    pi.Assemble();
    pi.UseDevice(true);
    dot += -(pi * E.Imag()) + 1i * (pi * E.Real());
    Mpi::GlobalSum(1, &dot, E.ParFESpace()->GetComm());
    return weight * dot;
  }
  else
  {
    double rdot = dot.real();
    Mpi::GlobalSum(1, &rdot, E.ParFESpace()->GetComm());
    return weight * rdot;
  }
}

std::complex<double> LumpedPortData::GetSParameter(GridFunction &E) const
{
  // The S-parameter is the port voltage normalized by the peak incident voltage of a unit
  // time-averaged power wave referenced to R_ref, V_ref = sqrt(2 R_ref). Equivalently, it
  // is the projection onto the incident mode, ∫ E ⋅ H_inc dS with H_inc = sqrt(2) / (W n
  // sqrt(R_ref)), divided by the full power overlap V_inc I_inc = 2 of that mode. For
  // purely reactive ports, use the same unit reference resistance as the excitation source.
  return GetVoltage(E) / GetReferenceVoltage();
}

std::complex<double> LumpedPortData::GetVoltage(GridFunction &E) const
{
  // Compute the average voltage across the port using the same mode-overlap machinery as
  // S-parameters, with the voltage normalization coefficient, which has no Floquet phase.
  const bool floquet = floquet_k.Size() > 0;
  if (!v_func && !floquet)
  {
    std::vector<SurfaceModeCoefficient> modes;
    modes.reserve(elems.size());
    for (const auto &elem : elems)
    {
      modes.push_back(
          GetModeCoefficient(*elem, 1.0 / (elem->GetGeometryWidth() * elems.size())));
    }
    v_func = std::make_unique<SurfaceFunctional>(mat_op.GetMesh(), *E.ParFESpace(), modes);
  }
  if (v_func && v_func->IsValid())
  {
    return v_func->EvalModeOverlap(E);
  }
  const auto &mesh = *E.ParFESpace()->GetParMesh();
  if (!floquet && mesh.Dimension() == 3 && mesh.SpaceDimension() == 3)
  {
    MFEM_VERIFY(v_func && v_func->IsValid(),
                "libCEED lumped-port voltage postprocessing could not assemble for a "
                "supported 3D port surface!");
  }

  InitializeLinearForms(*E.ParFESpace());
  std::complex<double> dot((*v) * E.Real(), 0.0);
  if (E.HasImag())
  {
    dot.imag((*v) * E.Imag());
  }
  if (floquet)
  {
    dot -= 1i * std::complex<double>((*v_imag) * E.Real(), (*v_imag) * E.Imag());
  }
  Mpi::GlobalSum(1, &dot, E.GetComm());
  return dot;
}

void LumpedPortData::AddDampingBdrCoefficients(double coeff,
                                               MaterialPropertyCoefficient &fb) const
{
  if (std::abs(R) > 0.0)
  {
    for (const auto &elem : elems)
    {
      const double Rs = R * GetToSquare(*elem);
      fb.AddMaterialProperty(mat_op.GetCeedBdrAttributes(elem->GetAttrList()), coeff / Rs);
    }
  }
}

double LumpedPortData::GetResistorPower(const FiniteElementSpace &nd_fespace,
                                        const GridFunction &E) const
{
  MFEM_VERIFY(E.ParFESpace() == &nd_fespace.Get(),
              "Lumped port resistor power requires a field on the given ND space!");
  if (std::abs(R) == 0.0)
  {
    return 0.0;
  }
  if (!resistor_op)
  {
    MaterialPropertyCoefficient fb(mat_op.MaxCeedBdrAttribute());
    AddDampingBdrCoefficients(1.0, fb);
    BilinearForm c(nd_fespace);
    // The operator is only applied, never fully assembled.
    c.SkipZeroCoefficientElements();
    if (!fb.empty())  // Empty on a process without port boundary elements
    {
      c.AddBoundaryIntegrator<VectorFEMassIntegrator>(fb);
    }
    resistor_op = c.PartialAssemble();
  }
  MFEM_ASSERT(resistor_op->Width() == E.Real().Size(),
              "Lumped port resistor operator does not match the field space!");
  Vector CE(resistor_op->Height());
  CE.UseDevice(true);
  resistor_op->Mult(E.Real(), CE);
  double dot = linalg::LocalDot(E.Real(), CE);
  if (E.HasImag())
  {
    resistor_op->Mult(E.Imag(), CE);
    dot += linalg::LocalDot(E.Imag(), CE);
  }
  Mpi::GlobalSum(1, &dot, E.GetComm());
  return electromagnetics::TimeAverageWeight(E.HasImag()) * dot;
}

LumpedPortOperator::LumpedPortOperator(
    const std::map<int, config::LumpedPortData> &lumpedport, const Units &units,
    const MaterialOperator &mat_op, const mfem::ParMesh &mesh)
{
  SetUpBoundaryProperties(lumpedport, mat_op, mesh);
  PrintBoundaryInfo(units, mesh);
}

LumpedPortOperator::LumpedPortOperator(const IoData &iodata, const MaterialOperator &mat_op,
                                       const mfem::ParMesh &mesh)
  : LumpedPortOperator(iodata.boundaries.lumpedport, iodata.units, mat_op, mesh)
{
}

void LumpedPortOperator::SetUpBoundaryProperties(
    const std::map<int, config::LumpedPortData> &lumpedport, const MaterialOperator &mat_op,
    const mfem::ParMesh &mesh)
{
  // Check that lumped port boundary attributes have been specified correctly.
  if (!lumpedport.empty())
  {
    int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
    mfem::Array<int> bdr_attr_marker(bdr_attr_max), port_marker(bdr_attr_max);
    bdr_attr_marker = 0;
    port_marker = 0;
    for (auto attr : mesh.bdr_attributes)
    {
      bdr_attr_marker[attr - 1] = 1;
    }
    for (const auto &[idx, data] : lumpedport)
    {
      for (const auto &elem : data.elements)
      {
        for (auto attr : elem.attributes)
        {
          MFEM_VERIFY(attr > 0 && attr <= bdr_attr_max,
                      "Port boundary attribute tags must be non-negative and correspond to "
                      "boundaries in the mesh!");
          MFEM_VERIFY(bdr_attr_marker[attr - 1],
                      "Unknown port boundary attribute " << attr << "!");
          MFEM_VERIFY(!data.active || !port_marker[attr - 1],
                      "Boundary attribute is assigned to more than one lumped port!");
          port_marker[attr - 1] = 1;
        }
      }
    }
  }

  // Set up lumped port data structures.
  for (const auto &[idx, data] : lumpedport)
  {
    ports.try_emplace(idx, data, mat_op, mesh);
  }
}

void LumpedPortOperator::SetUpFloquetPhase(const config::PeriodicBoundaryData &periodic,
                                           bool uniform_sweep,
                                           mfem::ParFiniteElementSpace &h1_fespace)
{
  // A port which touches periodic boundaries continues in the neighboring cells, where its
  // source has their phase: it is a source of the periodic part F of the field, without a
  // phase. The nodes of a mesh which is periodic itself are discontinuous.
  const auto &mesh = *h1_fespace.GetParMesh();
  const int bdr_attr_max = mesh::GetMaxBdrAttribute(mesh);
  mfem::Array<int> periodic_attr, periodic_tdofs, port_tdofs;
  for (const auto &pair : periodic.boundary_pairs)
  {
    periodic_attr.Append(pair.donor_attributes.data(), pair.donor_attributes.size());
    periodic_attr.Append(pair.receiver_attributes.data(), pair.receiver_attributes.size());
  }
  h1_fespace.GetEssentialTrueDofs(mesh::AttrToMarker(bdr_attr_max, periodic_attr, true),
                                  periodic_tdofs);
  const bool supported = uniform_sweep && !(periodic.boundary_pairs.empty() &&
                                            mesh.GetNodes()->FESpace()->IsDGSpace());
  std::vector<int> no_phase;
  for (auto &[idx, data] : ports)
  {
    mfem::Array<int> attr_list;
    for (const auto &elem : data.elems)
    {
      attr_list.Append(elem->GetAttrList());
    }
    h1_fespace.GetEssentialTrueDofs(mesh::AttrToMarker(bdr_attr_max, attr_list),
                                    port_tdofs);
    auto is_periodic = [&](int i) { return periodic_tdofs.FindSorted(i) >= 0; };
    bool touches = std::ranges::any_of(port_tdofs, is_periodic);
    Mpi::GlobalOr(1, &touches, mesh.GetComm());
    if (!touches && supported)
    {
      data.floquet_k = data.mat_op.GetWaveVector();
    }
    else if (!touches)
    {
      no_phase.push_back(idx);
    }
  }
  if (!no_phase.empty())
  {
    Mpi::Warning("The lumped ports {} do not include the phase of the Floquet wave vector: "
                 "it is only supported in uniform frequency sweeps, and on periodic meshes "
                 "only with \"BoundaryPairs\"!\n",
                 fmt::join(no_phase, ", "));
  }
}

bool LumpedPortOperator::PrepareFrequency(double omega)
{
  bool changed = false;
  for (auto &[idx, data] : ports)
  {
    if (data.floquet_k.Size() > 0 && data.mat_op.HasFloquetFrequencyScaling())
    {
      data.floquet_k.Set(omega, data.mat_op.GetWaveVector());
      changed = true;
    }
  }
  return changed;
}

void LumpedPortOperator::PrintBoundaryInfo(const Units &units, const mfem::ParMesh &mesh)
{
  if (ports.empty())
  {
    return;
  }
  fmt::memory_buffer buffer{};
  auto out = fmt::appender{buffer};
  using VT = Units::ValueType;

  // Print out BC info for all port attributes, for both active and inactive ports.
  fmt::format_to(out, "\nConfiguring Robin impedance BC for lumped ports at attributes:\n");
  for (const auto &[idx, data] : ports)
  {
    for (const auto &elem : data.elems)
    {
      for (auto attr : elem->GetAttrList())
      {
        fmt::format_to(out, " {:d}:", attr);
        if (std::abs(data.R) > 0.0)
        {
          double Rs = data.R * data.GetToSquare(*elem);
          fmt::format_to(out, " Rs = {:.3e} Ω/sq,",
                         units.Dimensionalize<VT::IMPEDANCE>(Rs));
        }
        if (std::abs(data.L) > 0.0)
        {
          double Ls = data.L * data.GetToSquare(*elem);
          fmt::format_to(out, " Ls = {:.3e} H/sq,",
                         units.Dimensionalize<VT::INDUCTANCE>(Ls));
        }
        if (std::abs(data.C) > 0.0)
        {
          double Cs = data.C / data.GetToSquare(*elem);
          fmt::format_to(out, " Cs = {:.3e} F/sq,",
                         units.Dimensionalize<VT::CAPACITANCE>(Cs));
        }
        fmt::format_to(out, " n = ({:+.1f})\n",
                       fmt::join(mesh::GetSurfaceNormal(mesh, attr), ","));
      }
    }
  }

  // Print out port info for all active ports.
  fmt::memory_buffer buffer_active{};
  for (const auto &[idx, data] : ports)
  {
    if (!data.active)
    {
      continue;
    }
    std::vector<std::string> active_port_str;
    if (std::abs(data.R) > 0.0)
    {
      active_port_str.emplace_back(
          fmt::format("R = {:.3e} Ω", units.Dimensionalize<VT::IMPEDANCE>(data.R)));
    }
    if (std::abs(data.L) > 0.0)
    {
      active_port_str.emplace_back(
          fmt::format("L = {:.3e} H", units.Dimensionalize<VT::INDUCTANCE>(data.L)));
    }
    if (std::abs(data.C) > 0.0)
    {
      active_port_str.emplace_back(
          fmt::format("C = {:.3e} F", units.Dimensionalize<VT::CAPACITANCE>(data.C)));
    }
    fmt::format_to(fmt::appender{buffer_active}, " Index = {:d}: {}\n", idx,
                   fmt::join(active_port_str, ", "));
  }
  if (buffer_active.size() > 0)
  {
    fmt::format_to(out, "\nConfiguring lumped port circuit properties:\n");
    buffer.append(buffer_active);
    buffer_active.clear();
  }

  // Print some information for excited lumped ports.
  for (const auto &[idx, data] : ports)
  {
    if (!data.HasExcitation())
    {
      continue;
    }

    // Show the excitation weight (amplitude and phase in (-180, 180] degrees) unless it is
    // the default unit weight.
    std::string weight_str;
    const std::complex<double> weight = data.GetExcitationWeight();
    if (weight != std::complex<double>(1.0, 0.0))
    {
      weight_str = fmt::format(", A = {:.3e}, φ = {:+.2f} deg", std::abs(weight),
                               std::arg(weight) * 180.0 / std::numbers::pi);
    }

    for (const auto &elem : data.elems)
    {
      for (auto attr : elem->GetAttrList())
      {
        fmt::format_to(fmt::appender{buffer_active}, " {:d}: Index = {:d}{}\n", attr, idx,
                       weight_str);
      }
    }
  }
  if (buffer_active.size() > 0)
  {
    fmt::format_to(out,
                   "\nConfiguring lumped port excitation source term at attributes:\n");
    buffer.append(buffer_active);
  }

  Mpi::Print("{}", fmt::to_string(buffer));
}

const LumpedPortData &LumpedPortOperator::GetPort(int idx) const
{
  auto it = ports.find(idx);
  MFEM_VERIFY(it != ports.end(), "Unknown lumped port index requested!");
  return it->second;
}

std::map<int, std::complex<double>> LumpedPortOperator::GetPowers(GridFunction &E,
                                                                  GridFunction &B) const
{
  std::map<int, std::complex<double>> powers;
  if (ports.empty())
  {
    return powers;
  }
  // Assemble one union-surface POWER functional for all disjoint lumped ports. The
  // SurfaceFunctional still accumulates per-boundary-element slots;
  // EvalComplexPowerByAttribute bins those slots back to the port indices, so no
  // processor-boundary or ghost-side behavior is weakened relative to the per-port path.
  if (!batched_power_bins.unavailable)
  {
    if (!batched_power_func)
    {
      auto &nd_fespace = *E.ParFESpace();
      const auto &mesh = *nd_fespace.GetParMesh();
      const int bdr_attr_max = mesh::GetMaxBdrAttribute(mesh);
      batched_power_bins.attr_to_port.SetSize(bdr_attr_max);
      for (int i = 0; i < batched_power_bins.attr_to_port.Size(); i++)
      {
        batched_power_bins.attr_to_port[i] = -1;
      }
      batched_power_bins.port_indices.clear();

      mfem::Array<int> attr_list;
      std::set<int> seen_attrs;
      bool can_batch = true;
      int bin = 0;
      for (const auto &[idx, data] : ports)
      {
        batched_power_bins.port_indices.push_back(idx);
        for (const auto &elem : data.elems)
        {
          for (int attr : elem->GetAttrList())
          {
            if (attr <= 0 || attr > bdr_attr_max || !seen_attrs.insert(attr).second)
            {
              can_batch = false;
              break;
            }
            attr_list.Append(attr);
            batched_power_bins.attr_to_port[attr - 1] = bin;
          }
          if (!can_batch)
          {
            break;
          }
        }
        if (!can_batch)
        {
          break;
        }
        bin++;
      }

      Mpi::GlobalAnd(1, &can_batch, nd_fespace.GetComm());

      if (can_batch && attr_list.Size() > 0)
      {
        const auto &data0 = ports.begin()->second;
        mfem::Array<int> attr_marker = mesh::AttrToMarker(bdr_attr_max, attr_list);

        mfem::Vector x0(mesh.SpaceDimension());
        x0 = 0.0;
        batched_power_func = std::make_unique<SurfaceFunctional>(
            data0.mat_op.GetMesh(), attr_marker, &nd_fespace, B.ParFESpace(), data0.mat_op,
            SurfaceFlux::POWER, /*two_sided*/ true, x0);
      }
      else
      {
        batched_power_bins.unavailable = true;
      }
    }

    if (batched_power_func && batched_power_func->IsValid())
    {
      // Same physical convention as LumpedPortData::GetPower: the raw complex overlap is
      // weighted by 1/2 for complex peak phasors to give the time-averaged power.
      const double weight = electromagnetics::TimeAverageWeight(E.HasImag());
      auto values = batched_power_func->EvalComplexPowerByAttribute(
          E, B, batched_power_bins.attr_to_port,
          static_cast<int>(batched_power_bins.port_indices.size()));
      for (std::size_t i = 0; i < batched_power_bins.port_indices.size(); i++)
      {
        powers.emplace(batched_power_bins.port_indices[i], weight * values[i]);
      }
      return powers;
    }
    if (batched_power_func)
    {
      if (E.ParFESpace()->GetParMesh()->Dimension() == 3 &&
          E.ParFESpace()->GetParMesh()->SpaceDimension() == 3)
      {
        MFEM_VERIFY(batched_power_func->IsValid(),
                    "libCEED batched lumped-port power postprocessing could not assemble "
                    "for supported 3D port surfaces!");
      }
      batched_power_bins.unavailable = true;
    }
  }

  for (const auto &[idx, data] : ports)
  {
    powers.emplace(idx, data.GetPower(E, B));
  }
  return powers;
}

std::map<int, std::complex<double>> LumpedPortOperator::GetVoltages(GridFunction &E) const
{
  std::map<int, std::complex<double>> voltages;
  if (ports.empty())
  {
    return voltages;
  }
  // Assemble one union-surface mode-overlap functional for all disjoint lumped ports.
  // EvalModeOverlapByAttribute bins per-boundary-element slots back to port indices,
  // avoiding one separate mode-overlap apply per port while preserving per-port values.
  if (!batched_voltage_bins.unavailable)
  {
    if (!batched_voltage_func)
    {
      auto &nd_fespace = *E.ParFESpace();
      const auto &mesh = *nd_fespace.GetParMesh();
      const int bdr_attr_max = mesh::GetMaxBdrAttribute(mesh);
      batched_voltage_bins.attr_to_port.SetSize(bdr_attr_max);
      for (int i = 0; i < batched_voltage_bins.attr_to_port.Size(); i++)
      {
        batched_voltage_bins.attr_to_port[i] = -1;
      }
      batched_voltage_bins.port_indices.clear();

      std::vector<SurfaceModeCoefficient> modes;
      std::set<int> seen_attrs;
      bool can_batch = true;
      int bin = 0;
      for (const auto &[idx, data] : ports)
      {
        batched_voltage_bins.port_indices.push_back(idx);
        can_batch = can_batch && data.floquet_k.Size() == 0;
        for (const auto &elem : data.elems)
        {
          SurfaceModeCoefficient mode = data.GetModeCoefficient(
              *elem, 1.0 / (elem->GetGeometryWidth() * data.elems.size()));
          for (int attr : mode.attr_list)
          {
            if (attr <= 0 || attr > bdr_attr_max || !seen_attrs.insert(attr).second)
            {
              can_batch = false;
              break;
            }
            batched_voltage_bins.attr_to_port[attr - 1] = bin;
          }
          if (!can_batch)
          {
            break;
          }
          modes.push_back(std::move(mode));
        }
        if (!can_batch)
        {
          break;
        }
        bin++;
      }

      Mpi::GlobalAnd(1, &can_batch, nd_fespace.GetComm());

      if (can_batch && !modes.empty())
      {
        const auto &data0 = ports.begin()->second;
        batched_voltage_func =
            std::make_unique<SurfaceFunctional>(data0.mat_op.GetMesh(), nd_fespace, modes);
      }
      else
      {
        batched_voltage_bins.unavailable = true;
      }
    }

    if (batched_voltage_func && batched_voltage_func->IsValid())
    {
      auto values = batched_voltage_func->EvalModeOverlapByAttribute(
          E, batched_voltage_bins.attr_to_port,
          static_cast<int>(batched_voltage_bins.port_indices.size()));
      for (std::size_t i = 0; i < batched_voltage_bins.port_indices.size(); i++)
      {
        voltages.emplace(batched_voltage_bins.port_indices[i], values[i]);
      }
      return voltages;
    }
    if (batched_voltage_func)
    {
      if (E.ParFESpace()->GetParMesh()->Dimension() == 3 &&
          E.ParFESpace()->GetParMesh()->SpaceDimension() == 3)
      {
        MFEM_VERIFY(batched_voltage_func->IsValid(),
                    "libCEED batched lumped-port voltage postprocessing could not "
                    "assemble for supported 3D port surfaces!");
      }
      batched_voltage_bins.unavailable = true;
    }
  }

  for (const auto &[idx, data] : ports)
  {
    voltages.emplace(idx, data.GetVoltage(E));
  }
  return voltages;
}

mfem::Array<int> LumpedPortOperator::GetAttrList() const
{
  mfem::Array<int> attr_list;
  for (const auto &[idx, data] : ports)
  {
    if (!data.active)
    {
      continue;
    }
    for (const auto &elem : data.elems)
    {
      attr_list.Append(elem->GetAttrList());
    }
  }
  return attr_list;
}

mfem::Array<int> LumpedPortOperator::GetExcitationAttrList(int excitation_idx) const
{
  mfem::Array<int> attr_list;
  for (const auto &[idx, data] : ports)
  {
    if (data.excitation != excitation_idx)
    {
      continue;
    }
    for (const auto &elem : data.elems)
    {
      attr_list.Append(elem->GetAttrList());
    }
  }
  return attr_list;
}

mfem::Array<int> LumpedPortOperator::GetRsAttrList() const
{
  mfem::Array<int> attr_list;
  for (const auto &[idx, data] : ports)
  {
    if (!data.active)
    {
      continue;
    }
    if (std::abs(data.R) > 0.0)
    {
      for (const auto &elem : data.elems)
      {
        attr_list.Append(elem->GetAttrList());
      }
    }
  }
  return attr_list;
}

mfem::Array<int> LumpedPortOperator::GetLsAttrList() const
{
  mfem::Array<int> attr_list;
  for (const auto &[idx, data] : ports)
  {
    if (!data.active)
    {
      continue;
    }
    if (std::abs(data.L) > 0.0)
    {
      for (const auto &elem : data.elems)
      {
        attr_list.Append(elem->GetAttrList());
      }
    }
  }
  return attr_list;
}

mfem::Array<int> LumpedPortOperator::GetCsAttrList() const
{
  mfem::Array<int> attr_list;
  for (const auto &[idx, data] : ports)
  {
    if (!data.active)
    {
      continue;
    }
    if (std::abs(data.C) > 0.0)
    {
      for (const auto &elem : data.elems)
      {
        attr_list.Append(elem->GetAttrList());
      }
    }
  }
  return attr_list;
}

void LumpedPortOperator::AddStiffnessBdrCoefficients(double coeff,
                                                     MaterialPropertyCoefficient &fb)
{
  // Add lumped inductor boundaries to the bilinear form.
  for (const auto &[idx, data] : ports)
  {
    if (!data.active)
    {
      continue;
    }
    if (std::abs(data.L) > 0.0)
    {
      for (const auto &elem : data.elems)
      {
        const double Ls = data.L * data.GetToSquare(*elem);
        fb.AddMaterialProperty(data.mat_op.GetCeedBdrAttributes(elem->GetAttrList()),
                               coeff / Ls);
      }
    }
  }
}

void LumpedPortOperator::AddDampingBdrCoefficients(double coeff,
                                                   MaterialPropertyCoefficient &fb)
{
  // Add lumped resistor boundaries to the bilinear form.
  for (const auto &[idx, data] : ports)
  {
    if (!data.active)
    {
      continue;
    }
    data.AddDampingBdrCoefficients(coeff, fb);
  }
}

void LumpedPortOperator::AddMassBdrCoefficients(double coeff,
                                                MaterialPropertyCoefficient &fb)
{
  // Add lumped capacitance boundaries to the bilinear form.
  for (const auto &[idx, data] : ports)
  {
    if (!data.active)
    {
      continue;
    }
    if (std::abs(data.C) > 0.0)
    {
      for (const auto &elem : data.elems)
      {
        const double Cs = data.C / data.GetToSquare(*elem);
        fb.AddMaterialProperty(data.mat_op.GetCeedBdrAttributes(elem->GetAttrList()),
                               coeff * Cs);
      }
    }
  }
}

void LumpedPortOperator::AddExcitationBdrCoefficients(int excitation_idx,
                                                      SumVectorCoefficient &fbr,
                                                      SumVectorCoefficient &fbi,
                                                      bool time_harmonic)
{
  // Construct the RHS source term for lumped port boundaries, which looks like -U_inc =
  // +2 iω/R_ref E_inc for a port boundary with an incident field E_inc, where R_ref is the
  // real reference resistance from GetExcitationRefResistance() (the port R, or the unit
  // internal reference for a purely reactive R == 0 port; any port reactance acts through
  // the system-matrix termination iω/Z_s, not through this drive coefficient). The chosen
  // incident field magnitude corresponds to a unit incident power over the full port
  // boundary, referenced to R_ref: unit time-averaged power for a time-harmonic excitation
  // (peak amplitude sqrt(2) larger than for a unit product of the phasors), unit
  // instantaneous power for a time domain one. See p. 49 and p. 82 of the COMSOL RF Module
  // manual for more detail.
  // The incident field of each port is scaled by its complex excitation weight a = A e^{iφ}
  // (GetExcitationWeight()), with the real part of the weighted coefficient added to fbr
  // and the imaginary part added to fbi, so the incident power is |a|² times the unit
  // power. The coefficients are frequency independent, except for a floquet_k which is not.
  // Note: The RHS returned here does not yet have the factor of (iω) included. The real
  // part (fbr) works for time domain simulations requiring RHS -U_inc(t), while the
  // imaginary part (fbi) is only nonzero for a phase that is not a multiple of 180
  // degrees, and is for the frequency domain only.
  const double amplitude = electromagnetics::UnitPowerAmplitude(time_harmonic);
  for (const auto &[idx, data] : ports)
  {
    if (data.excitation != excitation_idx)
    {
      continue;
    }
    const std::complex<double> weight = data.GetExcitationWeight();
    // Normalize the incident field to a real reference resistance. For a resistive port
    // this is the port resistance R (legacy behaviour, unchanged). For a purely reactive
    // excited port (R == 0) there is no real port resistance to reference the incident
    // power to, so we use the unit reference |Z_R| = 1 in internal units purely to define a
    // finite drive amplitude; the reactance itself acts through the system-matrix
    // termination, not through this normalization.
    const double R_ref = data.GetExcitationRefResistance();
    for (const auto &elem : data.elems)
    {
      const double Rs = R_ref * data.GetToSquare(*elem);
      const double Hinc =
          amplitude / std::sqrt(Rs * elem->GetGeometryWidth() * elem->GetGeometryLength() *
                                data.elems.size());
      if (data.floquet_k.Size() > 0)
      {
        for (const bool imag : {false, true})
        {
          (imag ? fbi : fbr)
              .AddCoefficient(std::make_unique<FloquetModeCoefficient>(
                  elem->GetModeCoefficient(2.0 * Hinc), data.floquet_k, weight, imag));
        }
        continue;
      }
      if (weight.real() != 0.0)
      {
        fbr.AddCoefficient(elem->GetModeCoefficient(2.0 * Hinc * weight.real()));
      }
      if (weight.imag() != 0.0)
      {
        fbi.AddCoefficient(elem->GetModeCoefficient(2.0 * Hinc * weight.imag()));
      }
    }
  }
}

}  // namespace palace
