// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2electrostaticserving.hpp"

#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <fmt/format.h>
#include <mfem.hpp>
#include "fem/coefficient.hpp"
#include "fem/gridfunction.hpp"
#include "models/identificationv2.hpp"
#include "models/identificationv2library.hpp"
#include "models/identificationv2walk.hpp"
#include "models/identificationv2wiring.hpp"
#include "models/laplaceoperator.hpp"
#include "models/materialoperator.hpp"
#include "models/surfacepostoperator.hpp"
#include "utils/constants.hpp"
#include "utils/iodata.hpp"
#include "utils/labels.hpp"

namespace palace::identv2
{

namespace
{

// The density's state of the part being read: Palace's E = -Grad V[f] on the ND space and
// the target entries' coefficients on it (each formed at its first sample).
struct PartDensity
{
  std::size_t f = std::numeric_limits<std::size_t>::max();
  std::unique_ptr<GridFunction> E;
  std::vector<std::unique_ptr<mfem::Coefficient>> coefficients;
};

}  // namespace

double InterfaceDensityAt(mfem::Coefficient &coefficient, mfem::ParMesh &mesh,
                          int interface, int be, const Point3 &x)
{
  mfem::ElementTransformation &T = *mesh.GetBdrElementTransformation(be);
  mfem::InverseElementTransformation inverse(&T);
  inverse.SetSolverType(mfem::InverseElementTransformation::Newton);
  inverse.SetInitialGuessType(mfem::InverseElementTransformation::Center);
  mfem::Vector point(const_cast<double *>(x.data()), 3);
  mfem::IntegrationPoint ip;
  if (inverse.Transform(point, ip) != mfem::InverseElementTransformation::Inside)
  {
    throw std::runtime_error(
        fmt::format("IDENTIFICATION v2 STOP in the serving: a sample of target interface "
                    "{} does not map into its boundary element {}",
                    interface, be));
  }
  T.SetIntPoint(&ip);
  return electromagnetics::TimeAverageWeight(false) * coefficient.Eval(T, ip);
}

SolvedRun ElectrostaticSolvedRun(const IoData &iodata, const ResponseCorrection &request,
                                 LaplaceOperator &laplace_op,
                                 const MaterialOperator &mat_op,
                                 const SurfacePostOperator &surf, std::span<const Vector> V)
{
  SolvedRun run;
  run.entries = owners::OwnerCellsTargetsOf(iodata, request.target_interfaces);
  run.density_degree = owners::DensityDegree(iodata);
  run.um_per_unit = iodata.units.Dimensionalize<Units::ValueType::LENGTH>(1.0) * 1.0e6;
  run.nm_per_unit = 1000.0 * run.um_per_unit;
  const PassRadius radius = PassRadiusOf(
      iodata, Version4Process(request, iodata.units.GetMeshLengthRelativeScale()));
  run.settings.models.t_um = kMatchingToleranceR * radius.R_um;
  run.settings.models.length_scale = 1.0 / run.um_per_unit;
  run.settings.models.walk.tau = kInFaceToleranceOverR * radius.R;
  run.settings.models.walk.delta_out = kDeltaOutOverR * radius.R;
  run.settings.models.walk.crack_attributes.insert(
      iodata.boundaries.cracked_attributes.begin(),
      iodata.boundaries.cracked_attributes.end());
  run.settings.order = iodata.solver.order;
  run.settings.R_um = radius.R_um;
  run.volt = iodata.units.Dimensionalize<Units::ValueType::VOLTAGE>(1.0);
  run.joule = iodata.units.Dimensionalize<Units::ValueType::ENERGY>(1.0);
  run.options.developer = request.developer;
  run.options.run = StoreRunKind::kElectrostatic;
  const int dim = laplace_op.GetH1Space().GetParMesh().SpaceDimension();
  run.epsilon = [&mat_op, dim](int attribute, mfem::DenseMatrix &eps)
  {
    const auto tensor = mat_op.GetPermittivityReal(attribute);
    eps.SetSize(dim);
    for (int i = 0; i < dim; i++)
    {
      for (int j = 0; j < dim; j++)
      {
        eps(i, j) = tensor(i, j);
      }
    }
  };
  std::vector<int> interface_of;
  for (const auto &entry : run.entries)
  {
    interface_of.push_back(entry.index);
  }
  auto state = std::make_shared<PartDensity>();
  run.density_part = [&laplace_op, V, state, n = interface_of.size()](std::size_t f)
  {
    if (f >= V.size())
    {
      throw std::runtime_error(fmt::format(
          "identification v2 serving: part {} of {} solved parts", f, V.size()));
    }
    const Operator &Grad = laplace_op.GetGradMatrix();
    Vector E(Grad.Height());
    E = 0.0;
    Grad.AddMult(V[f], E, -1.0);  // E = -Grad V, as the solve's post-processing forms it
    state->E = std::make_unique<GridFunction>(laplace_op.GetNDSpace());
    state->E->Real().SetFromTrueDofs(E);
    state->E->Real().ExchangeFaceNbrData();
    state->coefficients.clear();
    state->coefficients.resize(n);
    state->f = f;
  };
  run.density = [&laplace_op, &mat_op, &surf, state,
                 interface_of](std::int32_t e, std::size_t f, int be, const Point3 &x)
  {
    if (state->f != f || !state->E)
    {
      throw std::logic_error(fmt::format(
          "identification v2 serving: the density of part {} read before its E", f));
    }
    auto &coefficient = state->coefficients.at(static_cast<std::size_t>(e));
    const int interface = interface_of.at(static_cast<std::size_t>(e));
    if (!coefficient)
    {
      const auto &data = surf.eps_surfs.at(interface);
      if (data.flux_recovery)
      {
        throw std::runtime_error(fmt::format(
            "IDENTIFICATION v2 STOP in the serving: target interface {} asks for flux "
            "recovery; the new route's surface density reads E alone",
            interface));
      }
      coefficient = data.GetUnfilteredCoefficient(*state->E, nullptr, mat_op,
                                                  InterfaceDielectricComponent::TOTAL);
    }
    return InterfaceDensityAt(*coefficient, laplace_op.GetH1Space().GetParMesh(), interface,
                              be, x);
  };
  return run;
}

SolvedPart SolvedPartOf(const SourceRawEnergies &raw,
                        std::span<const owners::TargetEntry> entries,
                        const mfem::ParGridFunction &potential)
{
  SolvedPart part{&potential, raw.domain, {}};
  for (const auto &entry : entries)
  {
    const auto it = raw.interfaces.find(entry.index);
    if (it == raw.interfaces.end())
    {
      throw std::logic_error(fmt::format(
          "identification v2 serving: no raw energy of target interface {} at source {}",
          entry.index, raw.source));
    }
    part.raw_entry.push_back(it->second.energy);
  }
  return part;
}

V2Coverage V2CoverageOf(const V2Totals &totals, std::size_t type,
                        const CoverageThresholds &thresholds)
{
  const double within = totals.near_edge.at(type);
  if (!(within > 0.0))
  {
    return {CoverageStatus::NO_ENERGY, std::numeric_limits<double>::quiet_NaN()};
  }
  const double share =
      totals.by_cause.at(static_cast<std::size_t>(ServedBy::kRaw)).at(type) / within;
  return {CoverageStatusOfShares(0.0, 0.0, share, 0.0, thresholds), share};
}

std::vector<SurfaceParticipationRow>
V2ParticipationRows(const SourceRawEnergies &raw, const std::map<int, std::string> &types,
                    const std::set<int> &regions,
                    std::span<const owners::TargetEntry> entries,
                    const ServedPartResult &part, const CoverageThresholds &thresholds)
{
  if (part.rows.rows.size() != entries.size() ||
      part.ma.beyond_entry.size() != entries.size())
  {
    throw std::logic_error(fmt::format(
        "identification v2 serving: {} rows and {} MA values for {} target entries",
        part.rows.rows.size(), part.ma.beyond_entry.size(), entries.size()));
  }
  std::map<int, std::size_t> entry_of;
  for (std::size_t e = 0; e < entries.size(); e++)
  {
    entry_of[entries[e].index] = e;
  }
  bool partial = false;
  for (const auto &[word, count] : part.totals.pieces_without_d)
  {
    partial = partial || count > 0;
  }
  const auto Quality = [](double participation, double loss_tangent)
  {
    return participation == 0.0 || loss_tangent == 0.0
               ? mfem::infinity()
               : 1.0 / (participation * loss_tangent);
  };
  std::vector<SurfaceParticipationRow> rows;
  for (const auto &[interface, energy] : raw.interfaces)
  {
    SurfaceParticipationRow &row = rows.emplace_back();
    row.point = raw.source;
    row.interface = interface;
    const auto type = types.find(interface);
    row.type = type != types.end() ? type->second : std::string("Default");
    row.region = regions.count(interface) > 0;
    row.p_raw = energy.energy / raw.domain;
    row.q_raw = Quality(row.p_raw, energy.loss_tangent);
    const auto entry = entry_of.find(interface);
    if (entry == entry_of.end())
    {
      SetParticipationNotTarget(row);
      continue;
    }
    const std::size_t e = entry->second;
    const V2Row &v2 = part.rows.rows[e];
    row.identification_v2 = true;
    row.econs_partial = partial;
    if (entries[e].boxed)
    {
      row.reason = "a boxed target entry: not evaluated under identification v2";
      continue;
    }
    row.p_corrected = v2.corrected / part.totals.consistent_total;
    row.p_corrected_raw_total = v2.corrected / part.totals.raw_total;
    row.q_corrected = Quality(row.p_corrected, energy.loss_tangent);
    const V2Coverage coverage = V2CoverageOf(part.totals, v2.type, thresholds);
    row.coverage = std::string(CoverageStatusName(coverage.status));
    row.uncovered_share = coverage.raw_share;
    row.ma_library_unconverged =
        v2.type == ServedTypeOf(static_cast<int>(InterfaceDielectric::MA)) &&
        part.ma.beyond_entry[e] > 0.0;
  }
  return rows;
}

}  // namespace palace::identv2
