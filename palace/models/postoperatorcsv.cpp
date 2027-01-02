// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "postoperatorcsv.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <numbers>
#include <ranges>

#include <mfem.hpp>

#include "models/curlcurloperator.hpp"
#include "models/floquetportoperator.hpp"
#include "models/laplaceoperator.hpp"
#include "models/materialoperator.hpp"
#include "models/postoperator.hpp"
#include "models/spaceoperator.hpp"
#include "models/waveportoperator.hpp"
#include "utils/constants.hpp"
#include "utils/iodata.hpp"

namespace palace
{

// static
Measurement Measurement::Dimensionalize(const Units &units,
                                        const Measurement &nondim_measurement_cache)
{
  Measurement measurement_cache;
  measurement_cache.freq =
      units.Dimensionalize<Units::ValueType::FREQUENCY>(nondim_measurement_cache.freq) /
      (2 * std::numbers::pi);
  measurement_cache.ex_idx = nondim_measurement_cache.ex_idx;                        // NONE
  measurement_cache.Jcoeff_excitation = nondim_measurement_cache.Jcoeff_excitation;  // NONE
  measurement_cache.eigenmode_Q = nondim_measurement_cache.eigenmode_Q;              // NONE
  measurement_cache.error_abs = nondim_measurement_cache.error_abs;                  // NONE
  measurement_cache.error_bkwd = nondim_measurement_cache.error_bkwd;                // NONE
  measurement_cache.pml_energy_fraction =
      nondim_measurement_cache.pml_energy_fraction;  // NONE

  auto energy = [&units](const std::optional<double> &e) -> std::optional<double>
  {
    if (!e)
    {
      return std::nullopt;
    }
    return units.Dimensionalize<Units::ValueType::ENERGY>(*e);
  };
  measurement_cache.domain_E_field_energy_all =
      energy(nondim_measurement_cache.domain_E_field_energy_all);
  measurement_cache.domain_H_field_energy_all =
      units.Dimensionalize<Units::ValueType::ENERGY>(
          nondim_measurement_cache.domain_H_field_energy_all);
  measurement_cache.domain_E_field_energy_material =
      units.Dimensionalize<Units::ValueType::ENERGY>(
          nondim_measurement_cache.domain_E_field_energy_material);
  for (const auto &e : nondim_measurement_cache.domain_E_field_energy_i)
  {
    measurement_cache.domain_E_field_energy_i.emplace_back(
        Measurement::DomainData{e.idx, energy(e.energy), e.participation_ratio});
  }
  for (const auto &e : nondim_measurement_cache.domain_H_field_energy_i)
  {
    measurement_cache.domain_H_field_energy_i.emplace_back(
        Measurement::DomainData{e.idx, energy(e.energy), e.participation_ratio});
  }
  measurement_cache.lumped_port_capacitor_energy =
      units.Dimensionalize<Units::ValueType::ENERGY>(
          nondim_measurement_cache.lumped_port_capacitor_energy);
  measurement_cache.lumped_port_inductor_energy =
      units.Dimensionalize<Units::ValueType::ENERGY>(
          nondim_measurement_cache.lumped_port_inductor_energy);

  auto dimensionalize_port_post_data =
      [&units](const std::map<int, Measurement::PortPostData> &nondim)
  {
    std::map<int, Measurement::PortPostData> dim;
    for (const auto &[k, data] : nondim)
    {
      dim[k] = Measurement::PortPostData();
      dim[k].P = units.Dimensionalize<Units::ValueType::POWER>(data.P);
      dim[k].V = units.Dimensionalize<Units::ValueType::VOLTAGE>(data.V),
      dim[k].I = units.Dimensionalize<Units::ValueType::CURRENT>(data.I),
      dim[k].I_RLC = {units.Dimensionalize<Units::ValueType::CURRENT>(data.I_RLC[0]),
                      units.Dimensionalize<Units::ValueType::CURRENT>(data.I_RLC[1]),
                      units.Dimensionalize<Units::ValueType::CURRENT>(data.I_RLC[2])};
      dim[k].S = data.S;  // NONE
      dim[k].Z_PV = units.Dimensionalize<Units::ValueType::IMPEDANCE>(data.Z_PV);

      dim[k].inductor_energy =
          units.Dimensionalize<Units::ValueType::ENERGY>(data.inductor_energy);
      dim[k].capacitor_energy =
          units.Dimensionalize<Units::ValueType::ENERGY>(data.capacitor_energy);

      if (data.mode_port_kappa)
      {
        dim[k].mode_port_kappa =
            units.Dimensionalize<Units::ValueType::FREQUENCY>(*data.mode_port_kappa) /
            (2 * std::numbers::pi);
      }
      dim[k].quality_factor = data.quality_factor;                                  // NONE
      dim[k].inductive_energy_participation = data.inductive_energy_participation;  // NONE
    }
    return dim;
  };
  measurement_cache.lumped_port_vi =
      dimensionalize_port_post_data(nondim_measurement_cache.lumped_port_vi);
  measurement_cache.wave_port_vi =
      dimensionalize_port_post_data(nondim_measurement_cache.wave_port_vi);
  measurement_cache.floquet_port_s = nondim_measurement_cache.floquet_port_s;
  measurement_cache.floquet_circular_output =
      nondim_measurement_cache.floquet_circular_output;

  measurement_cache.probe_E_field = units.Dimensionalize<Units::ValueType::FIELD_E>(
      nondim_measurement_cache.probe_E_field);
  measurement_cache.probe_En_field = units.Dimensionalize<Units::ValueType::FIELD_E>(
      nondim_measurement_cache.probe_En_field);
  measurement_cache.probe_Bt_field = units.Dimensionalize<Units::ValueType::FIELD_B>(
      nondim_measurement_cache.probe_Bt_field);
  measurement_cache.probe_B_field = units.Dimensionalize<Units::ValueType::FIELD_B>(
      nondim_measurement_cache.probe_B_field);

  for (const auto &data : nondim_measurement_cache.surface_flux_i)
  {
    auto &flux = measurement_cache.surface_flux_i.emplace_back(data);
    if (data.type == SurfaceFlux::ELECTRIC)
    {
      flux.Phi *= units.GetScaleFactor<Units::ValueType::CAPACITANCE>();
      flux.Phi *= units.GetScaleFactor<Units::ValueType::VOLTAGE>();
    }
    else if (data.type == SurfaceFlux::MAGNETIC)
    {
      flux.Phi *= units.GetScaleFactor<Units::ValueType::INDUCTANCE>();
      flux.Phi *= units.GetScaleFactor<Units::ValueType::CURRENT>();
    }
    else if (data.type == SurfaceFlux::POWER)
    {
      flux.Phi *= units.GetScaleFactor<Units::ValueType::POWER>();
    }
  }

  for (const auto &data : nondim_measurement_cache.interface_eps_i)
  {
    auto &eps = measurement_cache.interface_eps_i.emplace_back(data);
    eps.energy = units.Dimensionalize<Units::ValueType::ENERGY>(data.energy);
  }
  for (const auto &data : nondim_measurement_cache.interface_edge_i)
  {
    auto &edge = measurement_cache.interface_edge_i.emplace_back(data);
    edge.distance = units.Dimensionalize<Units::ValueType::LENGTH>(data.distance);
    edge.energy_outside =
        units.Dimensionalize<Units::ValueType::ENERGY>(data.energy_outside);
    edge.energy_annulus =
        units.Dimensionalize<Units::ValueType::ENERGY>(data.energy_annulus);
  }
  for (const auto &data : nondim_measurement_cache.interface_local_edge_i)
  {
    auto &edge = measurement_cache.interface_local_edge_i.emplace_back(data);
    for (int d = 0; d < 3; d++)
    {
      edge.p0[d] = units.Dimensionalize<Units::ValueType::LENGTH>(data.p0[d]);
      edge.p1[d] = units.Dimensionalize<Units::ValueType::LENGTH>(data.p1[d]);
    }
    edge.length = units.Dimensionalize<Units::ValueType::LENGTH>(data.length);
    edge.distance = units.Dimensionalize<Units::ValueType::LENGTH>(data.distance);
    edge.energy_total = units.Dimensionalize<Units::ValueType::ENERGY>(data.energy_total);
    for (std::size_t component = 0; component < 2; component++)
    {
      edge.energy_total_polarized[component] =
          units.Dimensionalize<Units::ValueType::ENERGY>(
              data.energy_total_polarized[component]);
      edge.energy_inside_polarized[component] =
          units.Dimensionalize<Units::ValueType::ENERGY>(
              data.energy_inside_polarized[component]);
      edge.energy_annulus_polarized[component] =
          units.Dimensionalize<Units::ValueType::ENERGY>(
              data.energy_annulus_polarized[component]);
    }
    edge.energy_inside = units.Dimensionalize<Units::ValueType::ENERGY>(data.energy_inside);
    edge.energy_annulus =
        units.Dimensionalize<Units::ValueType::ENERGY>(data.energy_annulus);
    edge.energy_vertex_inside =
        units.Dimensionalize<Units::ValueType::ENERGY>(data.energy_vertex_inside);
    edge.energy_volume_annulus =
        units.Dimensionalize<Units::ValueType::ENERGY>(data.energy_volume_annulus);
    edge.energy_volume_vertex_annulus =
        units.Dimensionalize<Units::ValueType::ENERGY>(data.energy_volume_vertex_annulus);
    for (std::size_t component = 0; component < 6; component++)
    {
      edge.energy_volume_annulus_polarized[component] =
          units.Dimensionalize<Units::ValueType::ENERGY>(
              data.energy_volume_annulus_polarized[component]);
    }
  }

  measurement_cache.farfield.thetaphis =
      nondim_measurement_cache.farfield.thetaphis;  // NONE
  // The far field r E_∞ is a field times a distance, i.e. a voltage.
  measurement_cache.farfield.E_field = units.Dimensionalize<Units::ValueType::VOLTAGE>(
      nondim_measurement_cache.farfield.E_field);
  measurement_cache.farfield.E0 =
      units.Dimensionalize<Units::ValueType::FIELD_E>(nondim_measurement_cache.farfield.E0);
  measurement_cache.farfield.thetaphi_back =
      nondim_measurement_cache.farfield.thetaphi_back;  // NONE
  measurement_cache.farfield.E_back = units.Dimensionalize<Units::ValueType::VOLTAGE>(
      nondim_measurement_cache.farfield.E_back);

  // Mode analysis data: stored nondimensional, dimensionalize here.
  measurement_cache.mode_data = nondim_measurement_cache.mode_data;
  {
    const double kc = 1.0 / units.Dimensionalize<Units::ValueType::LENGTH>(1.0);
    measurement_cache.mode_data.kn *= kc;  // nondim → 1/m
    // n_eff is dimensionless, no conversion needed.

    const double V_scale = units.Dimensionalize<Units::ValueType::VOLTAGE>(1.0);
    for (auto &[idx, vr] : measurement_cache.mode_data.voltage)
    {
      vr.V *= V_scale;  // nondim → V
    }

    for (auto &[idx, result] : measurement_cache.mode_data.impedance)
    {
      if (result.has_impedance)
      {
        result.Z0 *= electromagnetics::Z0_;  // nondim → Ohm
      }
      if (result.has_vi_impedance)
      {
        result.Z_VI *= electromagnetics::Z0_;  // nondim → Ohm
      }
    }
  }

  return measurement_cache;
}

// static.
Measurement Measurement::Nondimensionalize(const Units &units,
                                           const Measurement &dim_measurement_cache)
{
  Measurement measurement_cache;
  measurement_cache.freq =
      units.Nondimensionalize<Units::ValueType::FREQUENCY>(dim_measurement_cache.freq) *
      (2 * std::numbers::pi);
  measurement_cache.ex_idx = dim_measurement_cache.ex_idx;                        // NONE
  measurement_cache.Jcoeff_excitation = dim_measurement_cache.Jcoeff_excitation;  // NONE
  measurement_cache.eigenmode_Q = dim_measurement_cache.eigenmode_Q;              // NONE
  measurement_cache.error_abs = dim_measurement_cache.error_abs;                  // NONE
  measurement_cache.error_bkwd = dim_measurement_cache.error_bkwd;                // NONE
  measurement_cache.pml_energy_fraction =
      dim_measurement_cache.pml_energy_fraction;  // NONE

  auto energy = [&units](const std::optional<double> &e) -> std::optional<double>
  {
    if (!e)
    {
      return std::nullopt;
    }
    return units.Nondimensionalize<Units::ValueType::ENERGY>(*e);
  };
  measurement_cache.domain_E_field_energy_all =
      energy(dim_measurement_cache.domain_E_field_energy_all);
  measurement_cache.domain_H_field_energy_all =
      units.Nondimensionalize<Units::ValueType::ENERGY>(
          dim_measurement_cache.domain_H_field_energy_all);
  measurement_cache.domain_E_field_energy_material =
      units.Nondimensionalize<Units::ValueType::ENERGY>(
          dim_measurement_cache.domain_E_field_energy_material);
  for (const auto &e : dim_measurement_cache.domain_E_field_energy_i)
  {
    measurement_cache.domain_E_field_energy_i.emplace_back(
        Measurement::DomainData{e.idx, energy(e.energy), e.participation_ratio});
  }
  for (const auto &e : dim_measurement_cache.domain_H_field_energy_i)
  {
    measurement_cache.domain_H_field_energy_i.emplace_back(
        Measurement::DomainData{e.idx, energy(e.energy), e.participation_ratio});
  }
  measurement_cache.lumped_port_capacitor_energy =
      units.Nondimensionalize<Units::ValueType::ENERGY>(
          dim_measurement_cache.lumped_port_capacitor_energy);
  measurement_cache.lumped_port_inductor_energy =
      units.Nondimensionalize<Units::ValueType::ENERGY>(
          dim_measurement_cache.lumped_port_inductor_energy);

  auto dimensionalize_port_post_data =
      [&units](const std::map<int, Measurement::PortPostData> &nondim)
  {
    std::map<int, Measurement::PortPostData> dim;
    for (const auto &[k, data] : nondim)
    {
      dim[k] = Measurement::PortPostData();
      dim[k].P = units.Nondimensionalize<Units::ValueType::POWER>(data.P);
      dim[k].V = units.Nondimensionalize<Units::ValueType::VOLTAGE>(data.V),
      dim[k].I = units.Nondimensionalize<Units::ValueType::CURRENT>(data.I),
      dim[k].I_RLC = {units.Nondimensionalize<Units::ValueType::CURRENT>(data.I_RLC[0]),
                      units.Nondimensionalize<Units::ValueType::CURRENT>(data.I_RLC[1]),
                      units.Nondimensionalize<Units::ValueType::CURRENT>(data.I_RLC[2])};
      dim[k].S = data.S;  // NONE
      dim[k].Z_PV = units.Nondimensionalize<Units::ValueType::IMPEDANCE>(data.Z_PV);

      dim[k].inductor_energy =
          units.Nondimensionalize<Units::ValueType::ENERGY>(data.inductor_energy);
      dim[k].capacitor_energy =
          units.Nondimensionalize<Units::ValueType::ENERGY>(data.capacitor_energy);

      if (data.mode_port_kappa)
      {
        dim[k].mode_port_kappa =
            units.Nondimensionalize<Units::ValueType::FREQUENCY>(*data.mode_port_kappa) *
            (2 * std::numbers::pi);
      }
      dim[k].quality_factor = data.quality_factor;                                  // NONE
      dim[k].inductive_energy_participation = data.inductive_energy_participation;  // NONE
    }
    return dim;
  };
  measurement_cache.lumped_port_vi =
      dimensionalize_port_post_data(dim_measurement_cache.lumped_port_vi);
  measurement_cache.wave_port_vi =
      dimensionalize_port_post_data(dim_measurement_cache.wave_port_vi);
  measurement_cache.floquet_port_s = dim_measurement_cache.floquet_port_s;
  measurement_cache.floquet_circular_output = dim_measurement_cache.floquet_circular_output;

  measurement_cache.probe_E_field = units.Nondimensionalize<Units::ValueType::FIELD_E>(
      dim_measurement_cache.probe_E_field);
  measurement_cache.probe_En_field = units.Nondimensionalize<Units::ValueType::FIELD_E>(
      dim_measurement_cache.probe_En_field);
  measurement_cache.probe_Bt_field = units.Nondimensionalize<Units::ValueType::FIELD_B>(
      dim_measurement_cache.probe_Bt_field);
  measurement_cache.probe_B_field = units.Nondimensionalize<Units::ValueType::FIELD_B>(
      dim_measurement_cache.probe_B_field);

  for (const auto &data : dim_measurement_cache.surface_flux_i)
  {
    auto &flux = measurement_cache.surface_flux_i.emplace_back(data);
    if (data.type == SurfaceFlux::ELECTRIC)
    {
      flux.Phi /= units.GetScaleFactor<Units::ValueType::CAPACITANCE>();
      flux.Phi /= units.GetScaleFactor<Units::ValueType::VOLTAGE>();
    }
    else if (data.type == SurfaceFlux::MAGNETIC)
    {
      flux.Phi /= units.GetScaleFactor<Units::ValueType::INDUCTANCE>();
      flux.Phi /= units.GetScaleFactor<Units::ValueType::CURRENT>();
    }
    else if (data.type == SurfaceFlux::POWER)
    {
      flux.Phi /= units.GetScaleFactor<Units::ValueType::POWER>();
    }
  }

  for (const auto &data : dim_measurement_cache.interface_eps_i)
  {
    auto &eps = measurement_cache.interface_eps_i.emplace_back(data);
    eps.energy = units.Nondimensionalize<Units::ValueType::ENERGY>(data.energy);
  }
  for (const auto &data : dim_measurement_cache.interface_edge_i)
  {
    auto &edge = measurement_cache.interface_edge_i.emplace_back(data);
    edge.distance = units.Nondimensionalize<Units::ValueType::LENGTH>(data.distance);
    edge.energy_outside =
        units.Nondimensionalize<Units::ValueType::ENERGY>(data.energy_outside);
    edge.energy_annulus =
        units.Nondimensionalize<Units::ValueType::ENERGY>(data.energy_annulus);
  }
  for (const auto &data : dim_measurement_cache.interface_local_edge_i)
  {
    auto &edge = measurement_cache.interface_local_edge_i.emplace_back(data);
    for (int d = 0; d < 3; d++)
    {
      edge.p0[d] = units.Nondimensionalize<Units::ValueType::LENGTH>(data.p0[d]);
      edge.p1[d] = units.Nondimensionalize<Units::ValueType::LENGTH>(data.p1[d]);
    }
    edge.length = units.Nondimensionalize<Units::ValueType::LENGTH>(data.length);
    edge.distance = units.Nondimensionalize<Units::ValueType::LENGTH>(data.distance);
    edge.energy_total =
        units.Nondimensionalize<Units::ValueType::ENERGY>(data.energy_total);
    for (std::size_t component = 0; component < 2; component++)
    {
      edge.energy_total_polarized[component] =
          units.Nondimensionalize<Units::ValueType::ENERGY>(
              data.energy_total_polarized[component]);
      edge.energy_inside_polarized[component] =
          units.Nondimensionalize<Units::ValueType::ENERGY>(
              data.energy_inside_polarized[component]);
      edge.energy_annulus_polarized[component] =
          units.Nondimensionalize<Units::ValueType::ENERGY>(
              data.energy_annulus_polarized[component]);
    }
    edge.energy_inside =
        units.Nondimensionalize<Units::ValueType::ENERGY>(data.energy_inside);
    edge.energy_annulus =
        units.Nondimensionalize<Units::ValueType::ENERGY>(data.energy_annulus);
    edge.energy_vertex_inside =
        units.Nondimensionalize<Units::ValueType::ENERGY>(data.energy_vertex_inside);
    edge.energy_volume_annulus =
        units.Nondimensionalize<Units::ValueType::ENERGY>(data.energy_volume_annulus);
    edge.energy_volume_vertex_annulus = units.Nondimensionalize<Units::ValueType::ENERGY>(
        data.energy_volume_vertex_annulus);
    for (std::size_t component = 0; component < 6; component++)
    {
      edge.energy_volume_annulus_polarized[component] =
          units.Nondimensionalize<Units::ValueType::ENERGY>(
              data.energy_volume_annulus_polarized[component]);
    }
  }

  measurement_cache.farfield.thetaphis = dim_measurement_cache.farfield.thetaphis;  // NONE
  measurement_cache.farfield.E_field = units.Nondimensionalize<Units::ValueType::VOLTAGE>(
      dim_measurement_cache.farfield.E_field);
  measurement_cache.farfield.E0 =
      units.Nondimensionalize<Units::ValueType::FIELD_E>(dim_measurement_cache.farfield.E0);
  measurement_cache.farfield.thetaphi_back =
      dim_measurement_cache.farfield.thetaphi_back;  // NONE
  measurement_cache.farfield.E_back = units.Nondimensionalize<Units::ValueType::VOLTAGE>(
      dim_measurement_cache.farfield.E_back);

  // Mode analysis data: inverse of the conversion in Dimensionalize.
  measurement_cache.mode_data = dim_measurement_cache.mode_data;
  {
    auto &mode_data = measurement_cache.mode_data;
    mode_data.kn *= units.GetScaleFactor<Units::ValueType::LENGTH>();  // 1/m → nondim
    for (auto &[idx, vr] : mode_data.voltage)
    {
      vr.V = units.Nondimensionalize<Units::ValueType::VOLTAGE>(vr.V);
    }
    for (auto &[idx, result] : mode_data.impedance)
    {
      if (result.has_impedance)
      {
        result.Z0 = units.Nondimensionalize<Units::ValueType::IMPEDANCE>(result.Z0);
      }
      if (result.has_vi_impedance)
      {
        result.Z_VI = units.Nondimensionalize<Units::ValueType::IMPEDANCE>(result.Z_VI);
      }
    }
  }

  return measurement_cache;
}

int PrecIndexCol(const ProblemType solver_t)
{
  switch (solver_t)
  {
    case ProblemType::DRIVEN:
    case ProblemType::TRANSIENT:
      return 8;
    case ProblemType::EIGENMODE:
    case ProblemType::ELECTROSTATIC:
    case ProblemType::MAGNETOSTATIC:
    case ProblemType::BOUNDARYMODE:
      return 2;
    default:
      return 8;
  }
}

namespace
{

constexpr std::string DimLabel(int i)
{
  switch (i)
  {
    // Note: Zero-based indexing here.
    case 0:
      return "x";
    case 1:
      return "y";
    case 2:
      return "z";
    default:
      return fmt::format("d{}", i);
  }
}

constexpr std::string LabelIndexCol(const ProblemType solver_t)
{
  switch (solver_t)
  {
    case ProblemType::DRIVEN:
      return "f (GHz)";
    case ProblemType::EIGENMODE:
    case ProblemType::BOUNDARYMODE:
      return "m";
    case ProblemType::ELECTROSTATIC:
    case ProblemType::MAGNETOSTATIC:
      return "i";
    case ProblemType::TRANSIENT:
      return "t (ns)";
    default:
      return "unknown";
  }
}

// Index checking when adding to a new excitation block: When adding data to data_col with
// index idx, checks that idx matches what is already written in the corresponding row of
// idx_col. Adds a new idx row to idx_col if needed.
void CheckAppendIndex(Column &idx_col, double idx_value, std::size_t m_idx_row)
{
  if (m_idx_row == idx_col.n_rows())
  {
    idx_col << idx_value;
  }
  else
  {
    // The index of a table reloaded for a restart holds the printed values, rounded to the
    // column's precision.
    auto current_idx = idx_col.data.at(m_idx_row);
    const auto prec = idx_col.float_precision.value_or(ColumnOptions().float_precision);
    const double tol = std::pow(10.0, -static_cast<double>(prec));
    MFEM_VERIFY(std::abs(idx_value - current_idx) <=
                    tol * std::max(std::abs(idx_value), std::abs(current_idx)),
                fmt::format("Writing data table at incorrect index. Data has index {} "
                            "while table is at {}",
                            idx_value, current_idx));
  }
}

}  // namespace

std::vector<std::size_t> _impl::table_expected_filling(std::size_t m_idx_row,
                                                       std::size_t ex_idx_i,
                                                       std::size_t nr_col_blocks)
{
  // Expected column group filling pattern. Include leading index (freq, ...). All
  // excitations have the rows before the current one. The leading index and the excitations
  // before the current one also have the current row.
  std::vector<std::size_t> filling_pattern(nr_col_blocks + 1, m_idx_row);
  std::fill_n(filling_pattern.begin(), (ex_idx_i > 0) ? ex_idx_i + 1 : 0, m_idx_row + 1);
  return filling_pattern;
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::MoveTableValidateReload(
    TableWithCSVFile &t_csv_base, Table &&t_ref,
    std::optional<std::size_t> rows_per_measurement)
{
  // For non-driven solvers or driven with default restart, no table was loaded.
  if (!reload_table)
  {
    t_csv_base.table = std::move(t_ref);
    return;
  }

  // At this point we have a non-default restart. We need to verify that (a) the structure
  // of the table is valid, (b) the cursor location matches the expected restart location.

  auto file = t_csv_base.get_csv_filepath();
  Table &t_base = t_csv_base.table;
  MFEM_VERIFY(!t_base.empty(),
              fmt::format("The data table loaded from path {} was empty, but the "
                          "simulation expected a restart with existing data!",
                          file));

  auto err_msg = fmt::format("The results table loaded from path {} contains pre-existing "
                             "data, but it does not match the "
                             "expected table structure.",
                             file);
  if (t_base.n_cols() != t_ref.n_cols())
  {
    MFEM_ABORT(fmt::format("{} [Mismatched number of columns: expected {}, got {}.]",
                           err_msg, t_base.n_cols(), t_ref.n_cols()))
  }
  std::vector<std::size_t> base_ex_idx_nrows;
  long current_ex_idx_v = std::numeric_limits<long>::max();
  for (std::size_t i = 0; i < t_base.n_cols(); i++)
  {
    auto &t_base_i = t_base[i];
    auto &t_ref_i = t_ref[i];

    if (t_base_i.header_text != t_ref_i.header_text)
    {
      MFEM_ABORT(fmt::format("{} [Mismatched column header: expected {}, got {}.]", err_msg,
                             t_base_i.header_text, t_ref_i.header_text))
    }
    // Since we cannot parse the column name (internal label) from the printed csv file or
    // other options from csv file, we will over-write them from t_ref.
    t_base_i.name = t_ref_i.name;
    t_base_i.column_group_idx = t_ref_i.column_group_idx;
    t_base_i.min_left_padding = t_ref_i.min_left_padding;
    t_base_i.float_precision = t_ref_i.float_precision;
    t_base_i.fmt_sign = t_ref_i.fmt_sign;
    t_base_i.print_as_int = t_ref_i.print_as_int;

    // Check that columns in same group have the same row number. Assumes that column groups
    // are contiguous. If no error, save row number to compare to expected pattern.
    if (t_base_i.column_group_idx != current_ex_idx_v)
    {
      current_ex_idx_v = t_base_i.column_group_idx;
      base_ex_idx_nrows.push_back(t_base_i.n_rows());
    }
    else
    {
      if (t_base_i.n_rows() != base_ex_idx_nrows.back())
      {
        MFEM_ABORT(fmt::format("{} [Mismatched rows in excitation {}.]", err_msg,
                               current_ex_idx_v))
      }
    }
  }
  // The names above were restored from the reference table, so rebuild the index the
  // name-based lookups use.
  t_csv_base.table.RebuildNameIndex();

  // Match expected column group pattern. Most tables append one row per measurement to
  // the current excitation's column group. A table with a block of rows per measurement
  // (the far-field table, which writes one row per far-field direction and records the
  // excitation in a column of its own instead) appends the same block to every column,
  // so every column group is filled to rows_per_measurement rows per measurement.
  std::vector<std::size_t> expected_ex_idx_nrows;
  const char *filling_desc = "by excitation";
  if (rows_per_measurement)
  {
    // The group structure scanned above was restored from the reference table, so
    // base_ex_idx_nrows holds one entry per reference table column group; only its
    // values, the row counts read back from disk, are validated here.
    expected_ex_idx_nrows.assign(base_ex_idx_nrows.size(),
                                 *rows_per_measurement *
                                     (row_i * ex_idx_v_all.size() + ex_idx_i));
    filling_desc = "per measurement";
  }
  else
  {
    expected_ex_idx_nrows =
        _impl::table_expected_filling(row_i, ex_idx_i, ex_idx_v_all.size());
  }

  // Copy over other options from reference table, since we don't recover them on load.
  t_csv_base.table.col_options = t_ref.col_options;

  MFEM_VERIFY(base_ex_idx_nrows == expected_ex_idx_nrows,
              fmt::format("{} [Specified restart position is incompatible with reloaded "
                          "file. Row filling {} expected {}, got {}]",
                          err_msg, filling_desc, expected_ex_idx_nrows, base_ex_idx_nrows))

  // Don't check index column (frequency) values or size. Size should match with sizing from
  // cursor from printer below. Values will be checked as new frequencies are written.
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::WriteTable(TableWithCSVFile &table)
{
  // Deferred tables are written together at a step boundary (the end of PrintAllCSVData),
  // so every file on disk ends on the same row.
  if (!defer_table_writes)
  {
    table.WriteTableIncremental();
  }
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::WriteTable(std::optional<TableWithCSVFile> &table)
{
  if (!table)
  {
    return;
  }
  if (table->table.n_rows() > 0)
  {
    table->WriteTableIncremental();
  }
  else
  {
    fs::remove(table->get_csv_filepath());
  }
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::FlushDeferredTables()
{
  WriteTable(domain_E);
  WriteTable(surface_F);
  WriteTable(surface_Q);
  WriteTable(probe_E);
  WriteTable(probe_En);
  WriteTable(probe_Bt);
  WriteTable(probe_B);
  WriteTable(surface_I);
  WriteTable(port_V);
  WriteTable(port_I);
  WriteTable(port_S);
  WriteTable(port_Z);
  WriteTable(floquet_port_S);
  WriteTable(farfield_E);
  WriteTable(farfield_rcs);
  WriteTable(rcs_monostatic);
  WriteTable(eig);
  WriteTable(mode_kn);
  WriteTable(mode_Z);
  WriteTable(mode_V);
  WriteTable(port_EPR);
  WriteTable(port_Q);
  last_deferred_flush = std::chrono::steady_clock::now();
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::FinalizeCSVData()
{
  if (defer_table_writes)
  {
    FlushDeferredTables();
  }
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::RemoveOmittedTable(const fs::path &file_name) const
{
  // Like WriteFullTableTrunc, which removes the previous file before writing it.
  if (!reload_table)
  {
    fs::remove(post_dir / file_name);
  }
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::InitializeDomainE(const DomainPostOperator &dom_post_op)
{
  domain_E = TableWithCSVFile(post_dir / "domain-E.csv", reload_table);

  Table t;  // Define table locally first due to potential reload.
  auto nr_expected_measurement_cols =
      1 + ex_idx_v_all.size() * 4 * (1 + dom_post_op.M_i.size());
  t.reserve(nr_expected_measurement_rows, nr_expected_measurement_cols);
  t.insert("idx", LabelIndexCol(solver_t), -1, 0, PrecIndexCol(solver_t), "");
  for (const auto ex_idx : ex_idx_v_all)
  {
    std::string ex_label = HasSingleExIdx() ? "" : fmt::format("[{}]", ex_idx);

    // The stored electric energy of a region, and its participation in the total, are
    // omitted where they are not available (a frequency-dependent material without a
    // stored electric energy), which is fixed for the run.
    const bool total_E = dom_post_op.HasStoredElectricFieldEnergy();
    if (total_E)
    {
      t.insert(fmt::format("Ee_{}", ex_idx), fmt::format("E_elec{} (J)", ex_label), ex_idx);
    }
    t.insert(fmt::format("Em_{}", ex_idx), fmt::format("E_mag{} (J)", ex_label), ex_idx);
    t.insert(fmt::format("Ec_{}", ex_idx), fmt::format("E_cap{} (J)", ex_label), ex_idx);
    t.insert(fmt::format("Ei_{}", ex_idx), fmt::format("E_ind{} (J)", ex_label), ex_idx);

    for (const auto &[idx, data] : dom_post_op.M_i)
    {
      if (dom_post_op.HasStoredDomainElectricFieldEnergy(idx))
      {
        t.insert(fmt::format("Ee_{}_{}", idx, ex_idx),
                 fmt::format("E_elec[{}]{} (J)", idx, ex_label), ex_idx);
        if (total_E)
        {
          t.insert(fmt::format("pe_{}_{}", idx, ex_idx),
                   fmt::format("p_elec[{}]{}", idx, ex_label), ex_idx);
        }
      }
      t.insert(fmt::format("Em_{}_{}", idx, ex_idx),
               fmt::format("E_mag[{}]{} (J)", idx, ex_label), ex_idx);
      t.insert(fmt::format("pm_{}_{}", idx, ex_idx),
               fmt::format("p_mag[{}]{}", idx, ex_label), ex_idx);
    }
  }
  MoveTableValidateReload(*domain_E, std::move(t));
  // No longer WriteFullTableTrunc here. We want to potentially reload and check all
  // measurement tables, which may have existing values, before overwriting anything. Just
  // write on first measurement.
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::PrintDomainE()
{
  if (!domain_E)  // trivial check: always written and we are always on root
  {
    return;
  }

  CheckAppendIndex(domain_E->table["idx"], row_idx_v, row_i);
  if (measurement_cache.domain_E_field_energy_all)
  {
    domain_E->table[fmt::format("Ee_{}", m_ex_idx)]
        << *measurement_cache.domain_E_field_energy_all;
  }
  domain_E->table[fmt::format("Em_{}", m_ex_idx)]
      << measurement_cache.domain_H_field_energy_all;
  domain_E->table[fmt::format("Ec_{}", m_ex_idx)]
      << measurement_cache.lumped_port_capacitor_energy;
  domain_E->table[fmt::format("Ei_{}", m_ex_idx)]
      << measurement_cache.lumped_port_inductor_energy;
  for (const auto &data : measurement_cache.domain_E_field_energy_i)
  {
    if (data.energy)
    {
      domain_E->table[fmt::format("Ee_{}_{}", data.idx, m_ex_idx)] << *data.energy;
    }
    if (data.participation_ratio)
    {
      domain_E->table[fmt::format("pe_{}_{}", data.idx, m_ex_idx)]
          << *data.participation_ratio;
    }
  }
  for (const auto &data : measurement_cache.domain_H_field_energy_i)
  {
    domain_E->table[fmt::format("Em_{}_{}", data.idx, m_ex_idx)] << data.energy.value();
    domain_E->table[fmt::format("pm_{}_{}", data.idx, m_ex_idx)]
        << data.participation_ratio.value();
  }
  WriteTable(*domain_E);
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::InitializeSurfaceF(const SurfacePostOperator &surf_post_op)
{
  if (surf_post_op.flux_surfs.empty())
  {
    return;
  }

  surface_F = TableWithCSVFile(post_dir / "surface-F.csv", reload_table);

  Table t;  // Define table locally first due to potential reload.
  auto nr_expected_measurement_cols = 1 + ex_idx_v_all.size() *
                                              (HasComplexGridFunction<solver_t>() ? 2 : 1) *
                                              surf_post_op.flux_surfs.size();
  t.reserve(nr_expected_measurement_rows, nr_expected_measurement_cols);
  t.insert("idx", LabelIndexCol(solver_t), -1, 0, PrecIndexCol(solver_t), "");
  for (const auto ex_idx : ex_idx_v_all)
  {
    std::string ex_label = HasSingleExIdx() ? "" : fmt::format("[{}]", ex_idx);
    for (const auto &[idx, data] : surf_post_op.flux_surfs)
    {
      switch (data.type)
      {
        case SurfaceFlux::ELECTRIC:
          if (HasComplexGridFunction<solver_t>())
          {
            t.insert(fmt::format("F_{}_{}_re", idx, ex_idx),
                     fmt::format("Re{{Φ_elec[{}]{}}} (C)", idx, ex_label), ex_idx);
            t.insert(fmt::format("F_{}_{}_im", idx, ex_idx),
                     fmt::format("Im{{Φ_elec[{}]{}}} (C)", idx, ex_label), ex_idx);
          }
          else
          {
            t.insert(fmt::format("F_{}_{}_re", idx, ex_idx),
                     fmt::format("Φ_elec[{}]{} (C)", idx, ex_label), ex_idx);
          }
          break;
        case SurfaceFlux::MAGNETIC:
          if (HasComplexGridFunction<solver_t>())
          {
            t.insert(fmt::format("F_{}_{}_re", idx, ex_idx),
                     fmt::format("Re{{Φ_mag[{}]{}}} (Wb)", idx, ex_label), ex_idx);
            t.insert(fmt::format("F_{}_{}_im", idx, ex_idx),
                     fmt::format("Im{{Φ_mag[{}]{}}} (Wb)", idx, ex_label), ex_idx);
          }
          else
          {
            t.insert(fmt::format("F_{}_{}_re", idx, ex_idx),
                     fmt::format("Φ_mag[{}]{} (Wb)", idx, ex_label), ex_idx);
          }
          break;
        case SurfaceFlux::POWER:
          t.insert(fmt::format("F_{}_{}_re", idx, ex_idx),
                   fmt::format("Φ_pow[{}]{} (W)", idx, ex_label), ex_idx);
          break;
      }
    }
  }
  MoveTableValidateReload(*surface_F, std::move(t));
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::PrintSurfaceF()
{
  if (!surface_F)
  {
    return;
  }
  CheckAppendIndex(surface_F->table["idx"], row_idx_v, row_i);
  for (const auto &data : measurement_cache.surface_flux_i)
  {
    surface_F->table[fmt::format("F_{}_{}_re", data.idx, m_ex_idx)] << data.Phi.real();
    if (HasComplexGridFunction<solver_t>() &&
        (data.type == SurfaceFlux::ELECTRIC || data.type == SurfaceFlux::MAGNETIC))
    {
      surface_F->table[fmt::format("F_{}_{}_im", data.idx, m_ex_idx)] << data.Phi.imag();
    }
  }
  WriteTable(*surface_F);
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::InitializeSurfaceQ(const SurfacePostOperator &surf_post_op,
                                                   bool total_energy)
{
  if (surf_post_op.eps_surfs.empty())
  {
    return;
  }
  // The participations are normalized by U, so omitted without it.
  if (!total_energy)
  {
    RemoveOmittedTable("surface-Q.csv");
    return;
  }
  surface_Q = TableWithCSVFile(post_dir / "surface-Q.csv", reload_table);

  Table t;  // Define table locally first due to potential reload.
  auto nr_expected_measurement_cols =
      1 + ex_idx_v_all.size() * (2 * surf_post_op.eps_surfs.size());
  t.reserve(nr_expected_measurement_rows, nr_expected_measurement_cols);
  t.insert("idx", LabelIndexCol(solver_t), -1, 0, PrecIndexCol(solver_t), "");
  for (const auto ex_idx : ex_idx_v_all)
  {
    std::string ex_label = HasSingleExIdx() ? "" : fmt::format("[{}]", ex_idx);
    for (const auto &[idx, data] : surf_post_op.eps_surfs)
    {
      t.insert(fmt::format("p_{}_{}", idx, ex_idx),
               fmt::format("p_surf[{}]{}", idx, ex_label), ex_idx);
      t.insert(fmt::format("Q_{}_{}", idx, ex_idx),
               fmt::format("Q_surf[{}]{}", idx, ex_label), ex_idx);
    }
  }
  MoveTableValidateReload(*surface_Q, std::move(t));
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::PrintSurfaceQ()
{
  if (!surface_Q)
  {
    return;
  }
  CheckAppendIndex(surface_Q->table["idx"], row_idx_v, row_i);

  for (const auto &data : measurement_cache.interface_eps_i)
  {
    surface_Q->table[fmt::format("p_{}_{}", data.idx, m_ex_idx)]
        << data.energy_participation;
    surface_Q->table[fmt::format("Q_{}_{}", data.idx, m_ex_idx)] << data.quality_factor;
  }
  WriteTable(*surface_Q);
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::InitializeSurfaceQEdge(
    const SurfacePostOperator &surf_post_op)
{
  InitializeSurfaceQEdge(surf_post_op.GetNInterfaceEdgeEntries());
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::InitializeSurfaceQEdge(std::size_t nr_entries)
{
  nr_interface_edge_entries = nr_entries;
  if (nr_interface_edge_entries == 0)
  {
    return;
  }

  surface_Q_edge = TableWithCSVFile(post_dir / "surface-Q-edge.csv", reload_table);
  Table reference;
  reference.reserve(
      nr_expected_measurement_rows * ex_idx_v_all.size() * nr_interface_edge_entries, 8);
  reference.insert("idx", LabelIndexCol(solver_t), 0, 0, PrecIndexCol(solver_t), "");
  reference.insert(Column("exc", "exc", 0, 0, 0, ""));
  reference["exc"].print_as_int = true;
  reference.insert(Column("interface", "interface", 0, 0, 0, ""));
  reference["interface"].print_as_int = true;
  reference.insert("distance", "R (m)");
  reference.insert("energy_outside", "E_out (J)");
  reference.insert("participation_outside", "p_out");
  reference.insert("energy_annulus", "E_ann (J)");
  reference.insert("participation_annulus", "p_ann");

  if (!reload_table)
  {
    surface_Q_edge->table = std::move(reference);
    return;
  }

  Table &loaded = surface_Q_edge->table;
  const auto file = surface_Q_edge->get_csv_filepath();
  MFEM_VERIFY(!loaded.empty(),
              fmt::format("The edge diagnostics table loaded from path {} was empty, but "
                          "the simulation expected a restart with existing data!",
                          file));
  MFEM_VERIFY(
      loaded.n_cols() == reference.n_cols(),
      fmt::format("The edge diagnostics table loaded from path {} has an incompatible "
                  "number of columns!",
                  file));
  const std::size_t expected_rows =
      (ex_idx_i * nr_expected_measurement_rows + row_i) * nr_interface_edge_entries;
  for (std::size_t i = 0; i < loaded.n_cols(); i++)
  {
    MFEM_VERIFY(loaded[i].header_text == reference[i].header_text,
                fmt::format("The edge diagnostics table loaded from path {} has an "
                            "incompatible column header!",
                            file));
    MFEM_VERIFY(loaded[i].n_rows() == expected_rows,
                fmt::format("The edge diagnostics table loaded from path {} has {} rows, "
                            "but {} rows were expected at the restart position!",
                            file, loaded[i].n_rows(), expected_rows));
    loaded[i].name = reference[i].name;
    loaded[i].column_group_idx = reference[i].column_group_idx;
    loaded[i].min_left_padding = reference[i].min_left_padding;
    loaded[i].float_precision = reference[i].float_precision;
    loaded[i].fmt_sign = reference[i].fmt_sign;
    loaded[i].print_as_int = reference[i].print_as_int;
  }
  // The names were reassigned directly: rebuild the name index the lookups use.
  loaded.RebuildNameIndex();
  loaded.col_options = reference.col_options;
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::PrintSurfaceQEdge()
{
  if (!surface_Q_edge)
  {
    return;
  }
  MFEM_VERIFY(measurement_cache.interface_edge_i.size() == nr_interface_edge_entries,
              "Unexpected number of interface edge diagnostics!");
  for (const auto &data : measurement_cache.interface_edge_i)
  {
    surface_Q_edge->table[0] << row_idx_v;
    surface_Q_edge->table[1] << static_cast<double>(m_ex_idx);
    surface_Q_edge->table[2] << static_cast<double>(data.idx);
    surface_Q_edge->table[3] << data.distance;
    surface_Q_edge->table[4] << data.energy_outside;
    surface_Q_edge->table[5] << data.participation_outside;
    surface_Q_edge->table[6] << data.energy_annulus;
    surface_Q_edge->table[7] << data.participation_annulus;
  }
  surface_Q_edge->WriteFullTableTrunc();
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::InitializeSurfaceQEdgeLocal(
    const SurfacePostOperator &surf_post_op)
{
  InitializeSurfaceQEdgeLocal(surf_post_op.GetNInterfaceLocalEdgeEntries());
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::InitializeSurfaceQEdgeLocal(std::size_t nr_entries)
{
  nr_interface_local_edge_entries = nr_entries;
  if (nr_interface_local_edge_entries == 0)
  {
    return;
  }

  surface_Q_edge_local =
      TableWithCSVFile(post_dir / "surface-Q-edge-local.csv", reload_table);
  Table reference;
  reference.reserve(nr_expected_measurement_rows * ex_idx_v_all.size() *
                        nr_interface_local_edge_entries,
                    56);
  reference.insert("idx", LabelIndexCol(solver_t), 0, 0, PrecIndexCol(solver_t), "");
  reference.insert(Column("exc", "exc", 0, 0, 0, ""));
  reference["exc"].print_as_int = true;
  reference.insert(Column("interface", "interface", 0, 0, 0, ""));
  reference["interface"].print_as_int = true;
  reference.insert(Column("edge", "edge", 0, 0, 0, ""));
  reference["edge"].print_as_int = true;
  reference.insert("distance", "R (m)");
  reference.insert("x0", "x0 (m)");
  reference.insert("y0", "y0 (m)");
  reference.insert("z0", "z0 (m)");
  reference.insert("x1", "x1 (m)");
  reference.insert("y1", "y1 (m)");
  reference.insert("z1", "z1 (m)");
  reference.insert("length", "L_edge (m)");
  reference.insert("energy_total", "E_total (J)");
  reference.insert("participation_total", "p_total");
  reference.insert("energy_inside", "E_in (J)");
  reference.insert("participation_inside", "p_in");
  reference.insert("energy_annulus", "E_ann (J)");
  reference.insert("participation_annulus", "p_ann");
  reference.insert("energy_volume_annulus", "E_bulk_ann (J)");
  reference.insert("participation_volume_annulus", "p_bulk_ann");
  reference.insert("energy_vertex_inside", "E_vertex_in (J)");
  reference.insert("participation_vertex_inside", "p_vertex_in");
  reference.insert("energy_volume_vertex_annulus", "E_bulk_vertex_ann (J)");
  reference.insert("participation_volume_vertex_annulus", "p_bulk_vertex_ann");
  reference.insert("energy_total_normal", "E_total_n (J)");
  reference.insert("participation_total_normal", "p_total_n");
  reference.insert("energy_total_tangential", "E_total_t (J)");
  reference.insert("participation_total_tangential", "p_total_t");
  reference.insert("energy_inside_normal", "E_in_n (J)");
  reference.insert("participation_inside_normal", "p_in_n");
  reference.insert("energy_inside_tangential", "E_in_t (J)");
  reference.insert("participation_inside_tangential", "p_in_t");
  reference.insert("energy_annulus_normal", "E_ann_n (J)");
  reference.insert("participation_annulus_normal", "p_ann_n");
  reference.insert("energy_annulus_tangential", "E_ann_t (J)");
  reference.insert("participation_annulus_tangential", "p_ann_t");
  for (const auto &[name, label] : std::array<std::pair<const char *, const char *>, 6>{
           {{"top_normal", "top_n"},
            {"top_transverse", "top_m"},
            {"top_longitudinal", "top_l"},
            {"bottom_normal", "bottom_n"},
            {"bottom_transverse", "bottom_m"},
            {"bottom_longitudinal", "bottom_l"}}})
  {
    reference.insert(fmt::format("energy_volume_annulus_{}", name),
                     fmt::format("E_bulk_{}_ann (J)", label));
    reference.insert(fmt::format("participation_volume_annulus_{}", name),
                     fmt::format("p_bulk_{}_ann", label));
  }
  reference.insert(Column("automatic", "automatic", 0, 0, 0, ""));
  reference["automatic"].print_as_int = true;
  reference.insert(Column("component", "component", 0, 0, 0, ""));
  reference["component"].print_as_int = true;
  reference.insert(Column("chain", "chain", 0, 0, 0, ""));
  reference["chain"].print_as_int = true;
  reference.insert(Column("vertex_type_0", "v0_type", 0, 0, 0, ""));
  reference["vertex_type_0"].print_as_int = true;
  reference.insert(Column("vertex_type_1", "v1_type", 0, 0, 0, ""));
  reference["vertex_type_1"].print_as_int = true;
  reference.insert("process_normal_x", "process_nx");
  reference.insert("process_normal_y", "process_ny");
  reference.insert("process_normal_z", "process_nz");

  if (!reload_table)
  {
    surface_Q_edge_local->table = std::move(reference);
    return;
  }

  Table &loaded = surface_Q_edge_local->table;
  const auto file = surface_Q_edge_local->get_csv_filepath();
  MFEM_VERIFY(!loaded.empty(),
              fmt::format("The local edge diagnostics table loaded from path {} was "
                          "empty, but the simulation expected a restart with existing "
                          "data!",
                          file));
  MFEM_VERIFY(loaded.n_cols() == reference.n_cols(),
              fmt::format("The local edge diagnostics table loaded from path {} has an "
                          "incompatible number of columns!",
                          file));
  const std::size_t expected_rows =
      (ex_idx_i * nr_expected_measurement_rows + row_i) * nr_interface_local_edge_entries;
  for (std::size_t i = 0; i < loaded.n_cols(); i++)
  {
    MFEM_VERIFY(loaded[i].header_text == reference[i].header_text,
                fmt::format("The local edge diagnostics table loaded from path {} has an "
                            "incompatible column header!",
                            file));
    MFEM_VERIFY(loaded[i].n_rows() == expected_rows,
                fmt::format("The local edge diagnostics table loaded from path {} has {} "
                            "rows, but {} rows were expected at the restart position!",
                            file, loaded[i].n_rows(), expected_rows));
    loaded[i].name = reference[i].name;
    loaded[i].column_group_idx = reference[i].column_group_idx;
    loaded[i].min_left_padding = reference[i].min_left_padding;
    loaded[i].float_precision = reference[i].float_precision;
    loaded[i].fmt_sign = reference[i].fmt_sign;
    loaded[i].print_as_int = reference[i].print_as_int;
  }
  // The names were reassigned directly: rebuild the name index the lookups use.
  loaded.RebuildNameIndex();
  loaded.col_options = reference.col_options;
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::PrintSurfaceQEdgeLocal()
{
  if (!surface_Q_edge_local)
  {
    return;
  }
  MFEM_VERIFY(measurement_cache.interface_local_edge_i.size() ==
                  nr_interface_local_edge_entries,
              "Unexpected number of local interface edge diagnostics!");
  for (const auto &data : measurement_cache.interface_local_edge_i)
  {
    surface_Q_edge_local->table[0] << row_idx_v;
    surface_Q_edge_local->table[1] << static_cast<double>(m_ex_idx);
    surface_Q_edge_local->table[2] << static_cast<double>(data.idx);
    surface_Q_edge_local->table[3] << static_cast<double>(data.edge);
    surface_Q_edge_local->table[4] << data.distance;
    surface_Q_edge_local->table[5] << data.p0[0];
    surface_Q_edge_local->table[6] << data.p0[1];
    surface_Q_edge_local->table[7] << data.p0[2];
    surface_Q_edge_local->table[8] << data.p1[0];
    surface_Q_edge_local->table[9] << data.p1[1];
    surface_Q_edge_local->table[10] << data.p1[2];
    surface_Q_edge_local->table[11] << data.length;
    surface_Q_edge_local->table[12] << data.energy_total;
    surface_Q_edge_local->table[13] << data.participation_total;
    surface_Q_edge_local->table[14] << data.energy_inside;
    surface_Q_edge_local->table[15] << data.participation_inside;
    surface_Q_edge_local->table[16] << data.energy_annulus;
    surface_Q_edge_local->table[17] << data.participation_annulus;
    surface_Q_edge_local->table[18] << data.energy_volume_annulus;
    surface_Q_edge_local->table[19] << data.participation_volume_annulus;
    surface_Q_edge_local->table[20] << data.energy_vertex_inside;
    surface_Q_edge_local->table[21] << data.participation_vertex_inside;
    surface_Q_edge_local->table[22] << data.energy_volume_vertex_annulus;
    surface_Q_edge_local->table[23] << data.participation_volume_vertex_annulus;
    surface_Q_edge_local->table[24] << data.energy_total_polarized[0];
    surface_Q_edge_local->table[25] << data.participation_total_polarized[0];
    surface_Q_edge_local->table[26] << data.energy_total_polarized[1];
    surface_Q_edge_local->table[27] << data.participation_total_polarized[1];
    surface_Q_edge_local->table[28] << data.energy_inside_polarized[0];
    surface_Q_edge_local->table[29] << data.participation_inside_polarized[0];
    surface_Q_edge_local->table[30] << data.energy_inside_polarized[1];
    surface_Q_edge_local->table[31] << data.participation_inside_polarized[1];
    surface_Q_edge_local->table[32] << data.energy_annulus_polarized[0];
    surface_Q_edge_local->table[33] << data.participation_annulus_polarized[0];
    surface_Q_edge_local->table[34] << data.energy_annulus_polarized[1];
    surface_Q_edge_local->table[35] << data.participation_annulus_polarized[1];
    for (std::size_t component = 0; component < 6; component++)
    {
      surface_Q_edge_local->table[36 + 2 * component]
          << data.energy_volume_annulus_polarized[component];
      surface_Q_edge_local->table[37 + 2 * component]
          << data.participation_volume_annulus_polarized[component];
    }
    surface_Q_edge_local->table[48] << static_cast<double>(data.automatic);
    surface_Q_edge_local->table[49] << static_cast<double>(data.component);
    surface_Q_edge_local->table[50] << static_cast<double>(data.chain);
    surface_Q_edge_local->table[51] << static_cast<double>(data.vertex_types[0]);
    surface_Q_edge_local->table[52] << static_cast<double>(data.vertex_types[1]);
    surface_Q_edge_local->table[53] << data.process_normal[0];
    surface_Q_edge_local->table[54] << data.process_normal[1];
    surface_Q_edge_local->table[55] << data.process_normal[2];
  }
  surface_Q_edge_local->WriteFullTableTrunc();
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::InitializeFarFieldE(const SurfacePostOperator &surf_post_op)
  requires(solver_t == ProblemType::DRIVEN || solver_t == ProblemType::EIGENMODE)
{
  if (!(surf_post_op.farfield.size() > 0))
  {
    return;
  }

  farfield_E = TableWithCSVFile(post_dir / "farfield-rE.csv", reload_table);

  Table t;  // Define table locally first due to potential reload.

  int v_dim = surf_post_op.GetVDim();
  int scale_col = 2 * v_dim;  // Real + Imag components
  int nr_expected_measurement_cols = 4 + scale_col;
  int nr_expected_measurement_rows =
      static_cast<int>(surf_post_op.farfield.size() * ex_idx_v_all.size());
  t.reserve(nr_expected_measurement_rows, nr_expected_measurement_cols);
  if constexpr (solver_t == ProblemType::EIGENMODE)
  {
    t.insert("idx", "m", -1, 0, PrecIndexCol(solver_t), "");
    t.insert("f_re", "f_re (GHz)");
    t.insert("f_im", "f_im (GHz)");
  }
  else
  {
    t.insert("idx", "f (GHz)", -1, 0, PrecIndexCol(solver_t), "");
  }
  {
    Column ex_col("exc", "exc", 0, PrecIndexCol(solver_t), {}, "");
    ex_col.print_as_int = true;
    t.insert(std::move(ex_col));
  }
  t.insert(Column("theta", "theta (deg.)", 0, PrecIndexCol(solver_t), {}, ""));
  t.insert(Column("phi", "phi (deg.)", 0, PrecIndexCol(solver_t), {}, ""));
  for (int i_dim = 0; i_dim < v_dim; i_dim++)
  {
    t.insert(fmt::format("rE{}_re", i_dim),
             fmt::format("r*Re{{E_{}}} (V)", DimLabel(i_dim)));
    t.insert(fmt::format("rE{}_im", i_dim),
             fmt::format("r*Im{{E_{}}} (V)", DimLabel(i_dim)));
  }

  // Unlike the other driven tables, each measurement (frequency, excitation) appends a
  // block of far-field.size() rows, one per direction, to every column, so the reload
  // validation must expect that block size instead of one row per excitation column
  // group.
  MoveTableValidateReload(*farfield_E, std::move(t), surf_post_op.farfield.size());
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::PrintFarFieldE(const SurfacePostOperator &surf_post_op)
  requires(solver_t == ProblemType::DRIVEN || solver_t == ProblemType::EIGENMODE)
{
  if (!farfield_E)
  {
    return;
  }
  int v_dim = surf_post_op.GetVDim();
  for (std::size_t i = 0; i < measurement_cache.farfield.thetaphis.size(); i++)
  {
    farfield_E->table["idx"] << row_idx_v;
    if constexpr (solver_t == ProblemType::EIGENMODE)
    {
      farfield_E->table["f_re"] << measurement_cache.freq.real();
      farfield_E->table["f_im"] << measurement_cache.freq.imag();
    }
    farfield_E->table["exc"] << static_cast<double>(m_ex_idx);
    const auto &[theta, phi] = measurement_cache.farfield.thetaphis[i];
    const auto &E_field = measurement_cache.farfield.E_field[i];

    // Print as degrees instead of radians.
    farfield_E->table["theta"] << 180 / std::numbers::pi * theta;
    farfield_E->table["phi"] << 180 / std::numbers::pi * phi;
    for (int i_dim = 0; i_dim < v_dim; i_dim++)
    {
      farfield_E->table[fmt::format("rE{}_re", i_dim)] << E_field[i_dim].real();
      farfield_E->table[fmt::format("rE{}_im", i_dim)] << E_field[i_dim].imag();
    }
  }
  WriteTable(*farfield_E);
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::InitializeFarFieldRCS(
    const SpaceOperator &fem_op, const SurfacePostOperator &surf_post_op)
  requires(solver_t == ProblemType::DRIVEN)
{
  const auto &plane_wave_op = fem_op.GetPlaneWaveOp();
  if (plane_wave_op.Empty() || surf_post_op.farfield.attr_list.Size() == 0)
  {
    return;
  }
  // The scattered field of an infinite periodic structure is a set of Floquet orders,
  // whose far field is not that of a bounded scatterer.
  if (plane_wave_op.IsPeriodicCell())
  {
    Mpi::Warning("The radar cross section of plane waves is not written on a periodic "
                 "cell: the scattered field of an infinite periodic structure is a set of "
                 "Floquet orders!\n");
    return;
  }

  // The radar cross section of the excitations with a plane wave only.
  std::vector<std::size_t> ex_idx_v_pw;
  for (const auto ex_idx : ex_idx_v_all)
  {
    if (plane_wave_op.GetExcitationPlaneWave(static_cast<int>(ex_idx)))
    {
      ex_idx_v_pw.push_back(ex_idx);
    }
  }
  if (ex_idx_v_pw.empty())
  {
    return;
  }

  // Bistatic radar cross section in the far-field directions, with the same rows as
  // farfield-rE.csv.
  if (surf_post_op.farfield.size() > 0)
  {
    farfield_rcs = TableWithCSVFile(post_dir / "farfield-rcs.csv", reload_table);
    Table t;  // Define table locally first due to potential reload.
    t.reserve(static_cast<int>(surf_post_op.farfield.size() * ex_idx_v_pw.size()), 7);
    t.insert("idx", "f (GHz)", -1, 0, PrecIndexCol(solver_t), "");
    {
      Column ex_col("exc", "exc", 0, PrecIndexCol(solver_t), {}, "");
      ex_col.print_as_int = true;
      t.insert(std::move(ex_col));
    }
    t.insert(Column("theta", "theta (deg.)", 0, PrecIndexCol(solver_t), {}, ""));
    t.insert(Column("phi", "phi (deg.)", 0, PrecIndexCol(solver_t), {}, ""));
    t.insert("sigma", "sigma (m²)");
    t.insert("sigma_theta", "sigma_theta (m²)");
    t.insert("sigma_phi", "sigma_phi (m²)");
    MoveTableValidateReload(*farfield_rcs, std::move(t), surf_post_op.farfield.size());
  }

  // Monostatic radar cross section of each plane wave, co- and cross-polarized with
  // respect to the incident polarization.
  rcs_monostatic = TableWithCSVFile(post_dir / "rcs-monostatic.csv", reload_table);
  Table t;  // Define table locally first due to potential reload.
  t.reserve(nr_expected_measurement_rows, 1 + 3 * ex_idx_v_pw.size());
  t.insert("idx", LabelIndexCol(solver_t), -1, 0, PrecIndexCol(solver_t), "");
  for (const auto ex_idx : ex_idx_v_pw)
  {
    std::string ex_label = HasSingleExIdx() ? "" : fmt::format("[{}]", ex_idx);
    t.insert(fmt::format("sigma_{}", ex_idx), fmt::format("sigma{} (m²)", ex_label),
             ex_idx);
    t.insert(fmt::format("sigma_co_{}", ex_idx), fmt::format("sigma_co{} (m²)", ex_label),
             ex_idx);
    t.insert(fmt::format("sigma_cross_{}", ex_idx),
             fmt::format("sigma_cross{} (m²)", ex_label), ex_idx);
  }
  MoveTableValidateReload(*rcs_monostatic, std::move(t));
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::PrintFarFieldRCS(const SpaceOperator &fem_op)
  requires(solver_t == ProblemType::DRIVEN)
{
  const auto &plane_wave_op = fem_op.GetPlaneWaveOp();
  const auto pw_idx = plane_wave_op.GetExcitationPlaneWave(static_cast<int>(m_ex_idx));
  if ((!farfield_rcs && !rcs_monostatic) || !pw_idx)
  {
    return;
  }
  // sigma = 4 pi |r E_s|² / |E_0|² in the far zone, for the scattered field E_s of the
  // incident plane wave of amplitude E_0 (positive, see config::PlaneWaveData).
  const auto &ff = measurement_cache.farfield;
  MFEM_ASSERT(ff.E0 > 0.0, "Missing plane wave amplitude for the radar cross section of "
                           "excitation "
                               << m_ex_idx << "!");
  const double scale = 4.0 * std::numbers::pi / (ff.E0 * ff.E0);
  auto Project = [](const std::array<std::complex<double>, 3> &E, const double(&u)[3])
  { return std::norm(E[0] * u[0] + E[1] * u[1] + E[2] * u[2]); };

  if (farfield_rcs)
  {
    for (std::size_t i = 0; i < ff.thetaphis.size(); i++)
    {
      const auto &[theta, phi] = ff.thetaphis[i];
      const double st = std::sin(theta), ct = std::cos(theta);
      const double sp = std::sin(phi), cp = std::cos(phi);
      const double theta_hat[3] = {ct * cp, ct * sp, -st};
      const double phi_hat[3] = {-sp, cp, 0.0};
      const double sigma_theta = scale * Project(ff.E_field[i], theta_hat);
      const double sigma_phi = scale * Project(ff.E_field[i], phi_hat);
      farfield_rcs->table["idx"] << row_idx_v;
      farfield_rcs->table["exc"] << static_cast<double>(m_ex_idx);
      farfield_rcs->table["theta"] << 180 / std::numbers::pi * theta;
      farfield_rcs->table["phi"] << 180 / std::numbers::pi * phi;
      farfield_rcs->table["sigma"] << sigma_theta + sigma_phi;
      farfield_rcs->table["sigma_theta"] << sigma_theta;
      farfield_rcs->table["sigma_phi"] << sigma_phi;
    }
    WriteTable(*farfield_rcs);
  }

  if (rcs_monostatic)
  {
    const auto &src = plane_wave_op.GetSource(*pw_idx);
    const double p[3] = {src.polarization(0), src.polarization(1), src.polarization(2)};
    const double q[3] = {src.direction(1) * p[2] - src.direction(2) * p[1],
                         src.direction(2) * p[0] - src.direction(0) * p[2],
                         src.direction(0) * p[1] - src.direction(1) * p[0]};
    const double sigma_co = scale * Project(ff.E_back, p);
    const double sigma_cross = scale * Project(ff.E_back, q);
    CheckAppendIndex(rcs_monostatic->table["idx"], row_idx_v, row_i);
    rcs_monostatic->table[fmt::format("sigma_{}", m_ex_idx)] << sigma_co + sigma_cross;
    rcs_monostatic->table[fmt::format("sigma_co_{}", m_ex_idx)] << sigma_co;
    rcs_monostatic->table[fmt::format("sigma_cross_{}", m_ex_idx)] << sigma_cross;
    WriteTable(*rcs_monostatic);
  }
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::InitializeProbeField(
    std::optional<TableWithCSVFile> &probe_tbl, const InterpolationOperator &interp_op,
    std::string_view file_name, std::string_view col_prefix, std::string_view label_base,
    std::string_view unit, int v_dim)
{
  if (interp_op.GetProbes().empty() || v_dim <= 0)
  {
    return;
  }
  probe_tbl = TableWithCSVFile(post_dir / std::string(file_name), reload_table);
  Table t;
  const int scale_col = (HasComplexGridFunction<solver_t>() ? 2 : 1) * v_dim;
  const auto nr_expected_measurement_cols =
      1 + ex_idx_v_all.size() * scale_col * interp_op.GetProbes().size();
  t.reserve(nr_expected_measurement_rows, nr_expected_measurement_cols);
  t.insert("idx", LabelIndexCol(solver_t), -1, 0, PrecIndexCol(solver_t), "");
  const bool scalar = (v_dim == 1);
  for (const auto ex_idx : ex_idx_v_all)
  {
    std::string ex_label = HasSingleExIdx() ? "" : fmt::format("[{}]", ex_idx);
    for (const auto &idx : interp_op.GetProbes())
    {
      for (int i_dim = 0; i_dim < v_dim; i_dim++)
      {
        auto col_key = scalar ? fmt::format("{}_{}_{}", col_prefix, idx, ex_idx)
                              : fmt::format("{}{}_{}_{}", col_prefix, i_dim, idx, ex_idx);
        auto label = scalar ? std::string(label_base)
                            : fmt::format("{}_{}", label_base, DimLabel(i_dim));
        if constexpr (HasComplexGridFunction<solver_t>())
        {
          t.insert(col_key + "_re",
                   fmt::format("Re{{{}[{}]{}}} ({})", label, idx, ex_label, unit), ex_idx);
          t.insert(col_key + "_im",
                   fmt::format("Im{{{}[{}]{}}} ({})", label, idx, ex_label, unit), ex_idx);
        }
        else
        {
          t.insert(col_key + "_re",
                   fmt::format("{}[{}]{} ({})", label, idx, ex_label, unit), ex_idx);
        }
      }
    }
  }
  MoveTableValidateReload(*probe_tbl, std::move(t));
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::PrintProbeField(
    std::optional<TableWithCSVFile> &probe_tbl, const InterpolationOperator &interp_op,
    const std::vector<std::complex<double>> &field, std::string_view col_prefix, int v_dim)
{
  if (!probe_tbl)
  {
    return;
  }
  MFEM_VERIFY(field.size() ==
                  static_cast<std::size_t>(v_dim) * interp_op.GetProbes().size(),
              fmt::format("Size mismatch: '{}' probe expected {} * {} = {} entries, got {}",
                          col_prefix, v_dim, interp_op.GetProbes().size(),
                          v_dim * interp_op.GetProbes().size(), field.size()));
  CheckAppendIndex(probe_tbl->table["idx"], row_idx_v, row_i);
  const bool scalar = (v_dim == 1);
  std::size_t i = 0;
  for (const auto &idx : interp_op.GetProbes())
  {
    for (int i_dim = 0; i_dim < v_dim; i_dim++)
    {
      const auto val = field[i * v_dim + i_dim];
      const auto col_key =
          scalar ? fmt::format("{}_{}_{}", col_prefix, idx, m_ex_idx)
                 : fmt::format("{}{}_{}_{}", col_prefix, i_dim, idx, m_ex_idx);
      probe_tbl->table[col_key + "_re"] << val.real();
      if constexpr (HasComplexGridFunction<solver_t>())
      {
        probe_tbl->table[col_key + "_im"] << val.imag();
      }
    }
    i++;
  }
  WriteTable(*probe_tbl);
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::InitializeProbeE(const InterpolationOperator &interp_op,
                                                 int v_dim)
{
  if constexpr (HasEGridFunction<solver_t>())
  {
    InitializeProbeField(probe_E, interp_op, "probe-E.csv", "E", "E", "V/m", v_dim);
  }
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::PrintProbeE(const InterpolationOperator &interp_op,
                                            int v_dim)
{
  PrintProbeField(probe_E, interp_op, measurement_cache.probe_E_field, "E", v_dim);
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::InitializeProbeEn(const InterpolationOperator &interp_op)
{
  if constexpr (solver_t == ProblemType::BOUNDARYMODE)
  {
    InitializeProbeField(probe_En, interp_op, "probe-En.csv", "En", "E_n", "V/m", 1);
  }
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::PrintProbeEn(const InterpolationOperator &interp_op)
{
  PrintProbeField(probe_En, interp_op, measurement_cache.probe_En_field, "En", 1);
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::InitializeProbeBt(const InterpolationOperator &interp_op,
                                                  int v_dim)
{
  InitializeProbeField(probe_Bt, interp_op, "probe-Bt.csv", "Bt", "Bt", "T", v_dim);
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::PrintProbeBt(const InterpolationOperator &interp_op,
                                             int v_dim)
{
  PrintProbeField(probe_Bt, interp_op, measurement_cache.probe_Bt_field, "Bt", v_dim);
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::InitializeProbeB(const InterpolationOperator &interp_op,
                                                 int v_dim)
{
  if constexpr (HasBGridFunction<solver_t>())
  {
    InitializeProbeField(probe_B, interp_op, "probe-B.csv", "B", "B", "Wb/m²", v_dim);
  }
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::PrintProbeB(const InterpolationOperator &interp_op,
                                            int v_dim)
{
  PrintProbeField(probe_B, interp_op, measurement_cache.probe_B_field, "B", v_dim);
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::InitializeSurfaceI(const SurfaceCurrentOperator &surf_j_op)
  requires(solver_t == ProblemType::DRIVEN || solver_t == ProblemType::TRANSIENT)
{
  if (!(surf_j_op.Size() > 0))
  {
    return;
  }
  surface_I = TableWithCSVFile(post_dir / "surface-I.csv", reload_table);

  Table t;  // Define table locally first due to potential reload.
  auto nr_expected_measurement_cols = 1 + ex_idx_v_all.size() * surf_j_op.Size();
  t.reserve(nr_expected_measurement_rows, nr_expected_measurement_cols);
  t.insert("idx", LabelIndexCol(solver_t), -1, 0, PrecIndexCol(solver_t), "");
  for (const auto ex_idx : ex_idx_v_all)
  {
    std::string ex_label = HasSingleExIdx() ? "" : fmt::format("[{}]", ex_idx);
    for (const auto &[idx, data] : surf_j_op)
    {
      t.insert(fmt::format("I_{}_{}", idx, ex_idx),
               fmt::format("I_inc[{}]{} (A)", idx, ex_label), ex_idx);
    }
  }
  MoveTableValidateReload(*surface_I, std::move(t));
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::PrintSurfaceI(const SurfaceCurrentOperator &surf_j_op,
                                              const Units &units)
  requires(solver_t == ProblemType::DRIVEN || solver_t == ProblemType::TRANSIENT)
{
  if (!surface_I)
  {
    return;
  }
  CheckAppendIndex(surface_I->table["idx"], row_idx_v, row_i);
  for (const auto &[idx, data] : surf_j_op)
  {
    auto I_inc_raw = data.GetExcitationCurrent() * measurement_cache.Jcoeff_excitation;
    auto I_inc = units.Dimensionalize<Units::ValueType::CURRENT>(I_inc_raw);
    surface_I->table[fmt::format("I_{}_{}", idx, m_ex_idx)] << I_inc;
  }
  WriteTable(*surface_I);
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::InitializePortVI(const SpaceOperator &fem_op)
  requires(solver_t == ProblemType::EIGENMODE || solver_t == ProblemType::DRIVEN ||
           solver_t == ProblemType::TRANSIENT)
{
  const auto &lumped_port_op = fem_op.GetLumpedPortOp();
  // Check if any wave ports have voltage coordinates configured.
  bool has_wave_port_voltage = false;
  if constexpr (std::is_same_v<fem_op_t<solver_t>, SpaceOperator>)
  {
    for (const auto &[idx, data] : fem_op.GetWavePortOp())
    {
      if (data.HasVoltageCoords())
      {
        has_wave_port_voltage = true;
        break;
      }
    }
  }
  if (lumped_port_op.Size() == 0 && !has_wave_port_voltage)
  {
    return;
  }
  // Currently only works for lumped ports.
  port_V = TableWithCSVFile(post_dir / "port-V.csv", reload_table);
  port_I = TableWithCSVFile(post_dir / "port-I.csv", reload_table);

  // The incident voltages and currents are written as real and imaginary parts when any
  // excited lumped port has a complex excitation weight, decided once for all excitations
  // so that the columns of every excitation have the same layout. Otherwise the columns
  // are unchanged from the unweighted case.
  complex_incident_port_VI = false;
  if constexpr (solver_t == ProblemType::DRIVEN || solver_t == ProblemType::TRANSIENT)
  {
    for (const auto &[idx, data] : lumped_port_op)
    {
      complex_incident_port_VI =
          complex_incident_port_VI || data.HasComplexExcitationWeight();
    }
  }

  Table tV;  // Define table locally first due to potential reload.
  Table tI;

  auto nr_expected_measurement_cols = 1 + ex_idx_v_all.size() * lumped_port_op.Size();
  tV.reserve(nr_expected_measurement_rows, nr_expected_measurement_cols);
  tI.reserve(nr_expected_measurement_rows, nr_expected_measurement_cols);

  tV.insert("idx", LabelIndexCol(solver_t), -1, 0, PrecIndexCol(solver_t), "");
  tI.insert("idx", LabelIndexCol(solver_t), -1, 0, PrecIndexCol(solver_t), "");
  for (const auto ex_idx : ex_idx_v_all)
  {
    std::string ex_label = HasSingleExIdx() ? "" : fmt::format("[{}]", ex_idx);

    // Print incident signal, if solver supports excitation on ports.
    if constexpr (solver_t == ProblemType::DRIVEN || solver_t == ProblemType::TRANSIENT)
    {
      auto ex_spec = fem_op.GetPortExcitations().excitations.at(ex_idx);
      for (const auto &idx : ex_spec.lumped_port)
      {
        if (complex_incident_port_VI)
        {
          tV.insert(fmt::format("reinc{}_{}", idx, ex_idx),
                    fmt::format("Re{{V_inc[{}]{}}} (V)", idx, ex_label), ex_idx);
          tV.insert(fmt::format("iminc{}_{}", idx, ex_idx),
                    fmt::format("Im{{V_inc[{}]{}}} (V)", idx, ex_label), ex_idx);
          tI.insert(fmt::format("reinc{}_{}", idx, ex_idx),
                    fmt::format("Re{{I_inc[{}]{}}} (A)", idx, ex_label), ex_idx);
          tI.insert(fmt::format("iminc{}_{}", idx, ex_idx),
                    fmt::format("Im{{I_inc[{}]{}}} (A)", idx, ex_label), ex_idx);
        }
        else
        {
          tV.insert(fmt::format("inc{}_{}", idx, ex_idx),
                    fmt::format("V_inc[{}]{} (V)", idx, ex_label), ex_idx);
          tI.insert(fmt::format("inc{}_{}", idx, ex_idx),
                    fmt::format("I_inc[{}]{} (A)", idx, ex_label), ex_idx);
        }
      }
    }
    for (const auto &[idx, data] : lumped_port_op)
    {
      if constexpr (HasComplexGridFunction<solver_t>())
      {
        tV.insert(fmt::format("re{}_{}", idx, ex_idx),
                  fmt::format("Re{{V[{}]{}}} (V)", idx, ex_label), ex_idx);
        tV.insert(fmt::format("im{}_{}", idx, ex_idx),
                  fmt::format("Im{{V[{}]{}}} (V)", idx, ex_label), ex_idx);
        tI.insert(fmt::format("re{}_{}", idx, ex_idx),
                  fmt::format("Re{{I[{}]{}}} (A)", idx, ex_label), ex_idx);
        tI.insert(fmt::format("im{}_{}", idx, ex_idx),
                  fmt::format("Im{{I[{}]{}}} (A)", idx, ex_label), ex_idx);
      }
      else
      {
        tV.insert(fmt::format("re{}_{}", idx, ex_idx),
                  fmt::format("V[{}]{} (V)", idx, ex_label), ex_idx);
        tI.insert(fmt::format("re{}_{}", idx, ex_idx),
                  fmt::format("I[{}]{} (A)", idx, ex_label), ex_idx);
      }
    }
    // Wave port voltage (when voltage coordinates are configured).
    if constexpr (std::is_same_v<fem_op_t<solver_t>, SpaceOperator>)
    {
      for (const auto &[idx, data] : fem_op.GetWavePortOp())
      {
        if (data.HasVoltageCoords())
        {
          tV.insert(fmt::format("re_w{}_{}", idx, ex_idx),
                    fmt::format("Re{{V_wp[{}]{}}} (V)", idx, ex_label), ex_idx);
          tV.insert(fmt::format("im_w{}_{}", idx, ex_idx),
                    fmt::format("Im{{V_wp[{}]{}}} (V)", idx, ex_label), ex_idx);
        }
      }
    }
    // Wave port voltage (when voltage coordinates are configured).
    if constexpr (std::is_same_v<fem_op_t<solver_t>, SpaceOperator>)
    {
      for (const auto &[idx, data] : fem_op.GetWavePortOp())
      {
        if (data.HasVoltageCoords())
        {
          tV.insert(fmt::format("re_w{}_{}", idx, ex_idx),
                    fmt::format("Re{{V_wp[{}]{}}} (V)", idx, ex_label), ex_idx);
          tV.insert(fmt::format("im_w{}_{}", idx, ex_idx),
                    fmt::format("Im{{V_wp[{}]{}}} (V)", idx, ex_label), ex_idx);
        }
      }
    }
  }
  MoveTableValidateReload(*port_V, std::move(tV));
  MoveTableValidateReload(*port_I, std::move(tI));
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::PrintPortVI(const LumpedPortOperator &lumped_port_op,
                                            const Units &units)
  requires(solver_t == ProblemType::EIGENMODE || solver_t == ProblemType::DRIVEN ||
           solver_t == ProblemType::TRANSIENT)
{
  if (!port_V)  // no need to recheck port_I
  {
    return;
  }
  // Currently only works for lumped ports.
  // Postprocess the frequency domain lumped port voltages and currents (complex magnitude
  // = sqrt(2) * RMS).

  CheckAppendIndex(port_V->table["idx"], row_idx_v, row_i);
  CheckAppendIndex(port_I->table["idx"], row_idx_v, row_i);

  if constexpr (solver_t == ProblemType::DRIVEN || solver_t == ProblemType::TRANSIENT)
  {
    // Incident voltage and current of the excited port: peak amplitudes of the unit time-
    // averaged power wave for the frequency domain, instantaneous amplitudes scaled by the
    // pulse envelope for the time domain.
    constexpr bool time_harmonic = (solver_t == ProblemType::DRIVEN);
    for (const auto &[idx, data] : lumped_port_op)
    {
      // Cast to avoid compiler warnings about types.
      if (static_cast<std::size_t>(data.excitation) == m_ex_idx)
      {
        // Weighted incident voltage a V_inc,0 and current a I_inc,0 of the port, with the
        // weight a = A exp(iφ) (a = 1 without weight) and the unit-power quantities V_inc,0
        // and I_inc,0 (GetExcitationVoltage and GetExcitationCurrent).
        auto Jcoeff = measurement_cache.Jcoeff_excitation;
        const std::complex<double> V_inc = data.GetIncidentVoltage(time_harmonic) * Jcoeff;
        const std::complex<double> I_inc = data.GetIncidentCurrent(time_harmonic) * Jcoeff;

        if (complex_incident_port_VI)
        {
          port_V->table[fmt::format("reinc{}_{}", idx, m_ex_idx)]
              << units.Dimensionalize<Units::ValueType::VOLTAGE>(V_inc.real());
          port_V->table[fmt::format("iminc{}_{}", idx, m_ex_idx)]
              << units.Dimensionalize<Units::ValueType::VOLTAGE>(V_inc.imag());
          port_I->table[fmt::format("reinc{}_{}", idx, m_ex_idx)]
              << units.Dimensionalize<Units::ValueType::CURRENT>(I_inc.real());
          port_I->table[fmt::format("iminc{}_{}", idx, m_ex_idx)]
              << units.Dimensionalize<Units::ValueType::CURRENT>(I_inc.imag());
        }
        else
        {
          // Real excitation weight: the imaginary parts vanish.
          port_V->table[fmt::format("inc{}_{}", idx, m_ex_idx)]
              << units.Dimensionalize<Units::ValueType::VOLTAGE>(V_inc.real());
          port_I->table[fmt::format("inc{}_{}", idx, m_ex_idx)]
              << units.Dimensionalize<Units::ValueType::CURRENT>(I_inc.real());
        }
      }
    }
  }

  for (const auto &[idx, data] : measurement_cache.lumped_port_vi)
  {
    port_V->table[fmt::format("re{}_{}", idx, m_ex_idx)] << data.V.real();
    port_I->table[fmt::format("re{}_{}", idx, m_ex_idx)] << data.I.real();

    if constexpr (HasComplexGridFunction<solver_t>())
    {
      port_V->table[fmt::format("im{}_{}", idx, m_ex_idx)] << data.V.imag();
      port_I->table[fmt::format("im{}_{}", idx, m_ex_idx)] << data.I.imag();
    }
  }
  // Wave port voltage (for ports with voltage coordinates configured).
  for (const auto &[idx, data] : measurement_cache.wave_port_vi)
  {
    auto key_re = fmt::format("re_w{}_{}", idx, m_ex_idx);
    if (port_V->table.has(key_re))
    {
      port_V->table[key_re] << data.V.real();
      port_V->table[fmt::format("im_w{}_{}", idx, m_ex_idx)] << data.V.imag();
    }
  }
  WriteTable(*port_V);
  WriteTable(*port_I);
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::InitializePortS(const SpaceOperator &fem_op)
  requires(solver_t == ProblemType::DRIVEN)
{
  auto nr_ports = fem_op.GetLumpedPortOp().Size() + fem_op.GetWavePortOp().Size();
  if (nr_ports == 0)
  {
    return;
  }
  // Only power-normalized port sources define S-parameters, so omitted without them.
  if (!fem_op.GetPortExcitations().HasSParameters())
  {
    RemoveOmittedTable("port-S.csv");
    return;
  }
  port_S = TableWithCSVFile(post_dir / "port-S.csv", reload_table);

  Table t;  // Define table locally first due to potential reload.

  auto nr_expected_measurement_cols = 1 + ex_idx_v_all.size() * nr_ports;
  t.reserve(nr_expected_measurement_rows, nr_expected_measurement_cols);
  t.insert("idx", "f (GHz)", -1, 0, PrecIndexCol(solver_t), "");

  for (const auto ex_idx : ex_idx_v_all)
  {
    auto insert_S = [&](int o_idx)
    {
      t.insert(fmt::format("abs_{}_{}", o_idx, ex_idx),
               fmt::format("|S[{}][{}]| (dB)", o_idx, ex_idx), ex_idx);
      t.insert(fmt::format("arg_{}_{}", o_idx, ex_idx),
               fmt::format("arg(S[{}][{}]) (deg.)", o_idx, ex_idx), ex_idx);
    };
    std::ranges::for_each(fem_op.GetLumpedPortOp() | std::views::keys, insert_S);
    std::ranges::for_each(fem_op.GetWavePortOp() | std::views::keys, insert_S);
  }
  MoveTableValidateReload(*port_S, std::move(t));
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::PrintPortS()
  requires(solver_t == ProblemType::DRIVEN)
{
  if (!port_S)
  {
    return;
  }
  CheckAppendIndex(port_S->table["idx"], row_idx_v, row_i);
  for (const auto &[idx, data] : measurement_cache.lumped_port_vi)
  {
    port_S->table[fmt::format("abs_{}_{}", idx, m_ex_idx)]
        << Measurement::Magnitude(data.S);
    port_S->table[fmt::format("arg_{}_{}", idx, m_ex_idx)] << Measurement::Phase(data.S);
  }
  for (const auto &[idx, data] : measurement_cache.wave_port_vi)
  {
    port_S->table[fmt::format("abs_{}_{}", idx, m_ex_idx)]
        << Measurement::Magnitude(data.S);
    port_S->table[fmt::format("arg_{}_{}", idx, m_ex_idx)] << Measurement::Phase(data.S);
  }
  WriteTable(*port_S);
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::InitializePortZ(const SpaceOperator &fem_op)
  requires(solver_t == ProblemType::DRIVEN)
{
  // Only create port-Z.csv when wave ports have voltage coordinates configured.
  bool has_wave_port_voltage = false;
  for (const auto &[idx, data] : fem_op.GetWavePortOp())
  {
    if (data.HasVoltageCoords())
    {
      has_wave_port_voltage = true;
      break;
    }
  }
  if (!has_wave_port_voltage)
  {
    return;
  }
  using fmt::format;
  port_Z = TableWithCSVFile(post_dir / "port-Z.csv", reload_table);

  Table t;
  t.reserve(nr_expected_measurement_rows, 10);
  t.insert("idx", "f (GHz)", -1, 0, PrecIndexCol(solver_t), "");

  // Mode characteristic impedance Z_PV[i] for each wave port with a VoltagePath
  // (excitation-independent, computed from the boundary mode field).
  for (const auto &[idx, data] : fem_op.GetWavePortOp())
  {
    if (data.HasVoltageCoords())
    {
      t.insert(format("re_z_pv_{}", idx), format("Re{{Z_PV[{}]}} (Ohm)", idx), -1);
      t.insert(format("im_z_pv_{}", idx), format("Im{{Z_PV[{}]}} (Ohm)", idx), -1);
    }
  }

  // Per-excitation total-field impedance Z[i][j] at port i during
  // excitation j (i.e., the input impedance the excitation source sees looking into the
  // port, after standing-wave transformation by the rest of the structure).
  for (const auto ex_idx : ex_idx_v_all)
  {
    std::string ex_label = HasSingleExIdx() ? "" : format("[{}]", ex_idx);
    for (const auto &[idx, data] : fem_op.GetWavePortOp())
    {
      if (data.HasVoltageCoords())
      {
        t.insert(format("re_z_{}_{}", idx, ex_idx),
                 format("Re{{Z[{}]{}}} (Ohm)", idx, ex_label), ex_idx);
        t.insert(format("im_z_{}_{}", idx, ex_idx),
                 format("Im{{Z[{}]{}}} (Ohm)", idx, ex_label), ex_idx);
      }
    }
  }
  MoveTableValidateReload(*port_Z, std::move(t));
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::InitializeFloquetPortS(const SpaceOperator &fem_op)
  requires(solver_t == ProblemType::DRIVEN)
{
  if (fem_op.GetFloquetPortOp().Empty())
  {
    return;
  }
  // Only power-normalized port sources and single plane waves define S-parameters, so
  // omitted without them. A plane wave has them, normalized to the plane wave, when it
  // enters the domain through one of the ports.
  auto has_floquet_port_s = [&fem_op](int ex_idx)
  {
    const auto [simple, type, idx] =
        fem_op.GetPortExcitations().excitations.at(ex_idx).IsSimple();
    return type != PortType::PlaneWave ||
           fem_op.GetFloquetPortOp()
               .GetIlluminatedPort(fem_op.GetPlaneWaveOp().GetSource(idx).direction)
               .has_value();
  };
  if (!fem_op.GetPortExcitations().HasFloquetPortSParameters() ||
      std::ranges::none_of(ex_idx_v_all, has_floquet_port_s))
  {
    RemoveOmittedTable("port-floquet-S.csv");
    return;
  }

  using fmt::format;
  floquet_port_S = TableWithCSVFile(post_dir / "port-floquet-S.csv", reload_table);

  Table t;
  t.reserve(nr_expected_measurement_rows, 100);
  t.insert("idx", "f (GHz)", -1, 0, PrecIndexCol(solver_t), "");

  auto floquet_uses_circular_output = [&fem_op](int ex_idx)
  {
    for (const auto &[port_idx, port] : fem_op.GetFloquetPortOp())
    {
      if (port.HasExcitation() && port.excitation == ex_idx)
      {
        return port.HasCircularExcitation();
      }
    }
    return false;
  };
  for (const auto ex_idx : ex_idx_v_all)
  {
    if (!has_floquet_port_s(ex_idx))
    {
      continue;
    }
    bool circular_output = floquet_uses_circular_output(ex_idx);
    for (const auto &[port_idx, port] : fem_op.GetFloquetPortOp())
    {
      for (const auto &order : port.GetOrders())
      {
        if (!HasFlag(order.use, FloquetModeUse::Output))
          continue;
        for (bool is_te : {true, false})
        {
          auto pol = circular_output ? (is_te ? "RHC" : "LHC") : (is_te ? "TE" : "TM");
          t.insert(
              format("abs_P{}_{}_{}_{}_exc{}", port_idx, order.m, order.n, pol, ex_idx),
              format("|S[P{}({};{}){}][{}]| (dB)", port_idx, order.m, order.n, pol, ex_idx),
              ex_idx);
          t.insert(
              format("arg_P{}_{}_{}_{}_exc{}", port_idx, order.m, order.n, pol, ex_idx),
              format("arg(S[P{}({};{}){}][{}]) (deg.)", port_idx, order.m, order.n, pol,
                     ex_idx),
              ex_idx);
        }
      }
    }
  }
  MoveTableValidateReload(*floquet_port_S, std::move(t));
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::PrintPortZ()
  requires(solver_t == ProblemType::DRIVEN)
{
  if (!port_Z)
  {
    return;
  }
  using fmt::format;
  CheckAppendIndex(port_Z->table["idx"], row_idx_v, row_i);
  for (const auto &[idx, data] : measurement_cache.wave_port_vi)
  {
    // Only write Z for ports that have voltage coordinates (columns in the table).
    if (!port_Z->table.has(format("re_z_{}_{}", idx, m_ex_idx)))
    {
      continue;
    }

    // Mode characteristic impedance Z_PV[i] (excitation-independent, written only
    // once on the first excitation per frequency to avoid duplicate rows).
    if (m_ex_idx == ex_idx_v_all.front() && port_Z->table.has(format("re_z_pv_{}", idx)))
    {
      port_Z->table[format("re_z_pv_{}", idx)] << data.Z_PV.real();
      port_Z->table[format("im_z_pv_{}", idx)] << data.Z_PV.imag();
    }

    // Per-excitation total-field impedance Z[i][j] = V / I. GetPower returns the
    // complex time-averaged power P = 1/2 ∫(E × H*)·n dS = 1/2 V I* for peak
    // phasors, so Z = |V|² / (2 conj(P)). This is direction-specific: Re{Z[i][i]}
    // is positive at the driven port, while Re{Z[i][j]} for i != j can be negative
    // at a passive port where power leaves the domain.
    if (std::abs(data.P) > 0.0)
    {
      auto Z = std::norm(data.V) / (2.0 * std::conj(data.P));
      port_Z->table[format("re_z_{}_{}", idx, m_ex_idx)] << Z.real();
      port_Z->table[format("im_z_{}_{}", idx, m_ex_idx)] << Z.imag();
    }
    else
    {
      port_Z->table[format("re_z_{}_{}", idx, m_ex_idx)] << 0.0;
      port_Z->table[format("im_z_{}_{}", idx, m_ex_idx)] << 0.0;
    }
  }
  WriteTable(*port_Z);
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::PrintFloquetPortS()
  requires(solver_t == ProblemType::DRIVEN)
{
  if (!floquet_port_S)
  {
    return;
  }
  using fmt::format;
  CheckAppendIndex(floquet_port_S->table["idx"], row_idx_v, row_i);
  for (const auto &[port_idx, S_map] : measurement_cache.floquet_port_s)
  {
    for (const auto &[key, S] : S_map)
    {
      auto [m, n, is_te] = key;
      auto pol = measurement_cache.floquet_circular_output ? (is_te ? "RHC" : "LHC")
                                                           : (is_te ? "TE" : "TM");
      auto abs_key = format("abs_P{}_{}_{}_{}_exc{}", port_idx, m, n, pol, m_ex_idx);
      auto arg_key = format("arg_P{}_{}_{}_{}_exc{}", port_idx, m, n, pol, m_ex_idx);
      floquet_port_S->table[abs_key] << Measurement::Magnitude(S);
      floquet_port_S->table[arg_key] << Measurement::Phase(S);
    }
  }
  // Pad columns of the current excitation that were not written this step (evanescent
  // orders carry no S-parameter) with NaN up to the current row. Only the current
  // excitation's column group is padded: in multi-excitation sweeps other excitations'
  // columns are written later at these same row indices, and padding them here would
  // misalign their data.
  std::size_t target_rows = row_i + 1;
  for (std::size_t ci = 0; ci < floquet_port_S->table.n_cols(); ci++)
  {
    auto &col = floquet_port_S->table[ci];
    if (col.column_group_idx != static_cast<long>(m_ex_idx))
    {
      continue;
    }
    while (col.n_rows() < target_rows)
    {
      col << std::numeric_limits<double>::quiet_NaN();
    }
  }
  WriteTable(*floquet_port_S);
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::InitializeEig(bool has_pml)
  requires(solver_t == ProblemType::EIGENMODE)
{
  eig = TableWithCSVFile(post_dir / "eig.csv");
  eig_pml = has_pml;
  eig->table.reserve(nr_expected_measurement_rows, eig_pml ? 7 : 6);
  eig->table.insert("idx", "m", -1, 0, PrecIndexCol(solver_t), "");
  eig->table.insert("f_re", "Re{f} (GHz)");
  eig->table.insert("f_im", "Im{f} (GHz)");
  eig->table.insert("q", "Q");
  eig->table.insert("err_back", "Error (Bkwd.)");
  eig->table.insert("err_abs", "Error (Abs.)");
  if (eig_pml)
  {
    eig->table.insert("pml", "PML fraction");
  }
  WriteTable(*eig);
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::PrintEig()
  requires(solver_t == ProblemType::EIGENMODE)
{
  if (!eig)  // trivial check
  {
    return;
  }
  eig->table["idx"] << row_idx_v;
  eig->table["f_re"] << measurement_cache.freq.real();
  eig->table["f_im"] << measurement_cache.freq.imag();
  eig->table["q"] << measurement_cache.eigenmode_Q;
  eig->table["err_back"] << measurement_cache.error_bkwd;
  eig->table["err_abs"] << measurement_cache.error_abs;
  if (eig_pml)
  {
    eig->table["pml"] << measurement_cache.pml_energy_fraction;
  }
  WriteTable(*eig);
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::InitializeEigPortEPR(
    const LumpedPortOperator &lumped_port_op, bool total_energy)
  requires(solver_t == ProblemType::EIGENMODE)
{
  auto has_L = [](const auto &port) { return std::abs(port.second.L) > 0.0; };
  std::ranges::copy(lumped_port_op | std::views::filter(has_L) | std::views::keys,
                    std::back_inserter(ports_with_L));
  if (ports_with_L.empty())
  {
    return;
  }
  // The participations are normalized by U, so omitted without it.
  if (!total_energy)
  {
    RemoveOmittedTable("port-EPR.csv");
    return;
  }
  port_EPR = TableWithCSVFile(post_dir / "port-EPR.csv");
  port_EPR->table.reserve(nr_expected_measurement_rows, 1 + ports_with_L.size());
  port_EPR->table.insert("idx", "m", -1, 0, PrecIndexCol(solver_t), "");
  for (const auto idx : ports_with_L)
  {
    port_EPR->table.insert(fmt::format("p_{}", idx), fmt::format("p[{}]", idx));
  }
  WriteTable(*port_EPR);
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::PrintEigPortEPR()
  requires(solver_t == ProblemType::EIGENMODE)
{
  if (!port_EPR)
  {
    return;
  }
  port_EPR->table["idx"] << row_idx_v;
  for (const auto idx : ports_with_L)
  {
    auto vi = measurement_cache.lumped_port_vi.at(idx);
    port_EPR->table[fmt::format("p_{}", idx)] << vi.inductive_energy_participation.value();
  }
  WriteTable(*port_EPR);
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::InitializeEigPortQ(const LumpedPortOperator &lumped_port_op,
                                                   bool total_energy)
  requires(solver_t == ProblemType::EIGENMODE)
{
  auto has_R = [](const auto &port) { return std::abs(port.second.R) > 0.0; };
  std::ranges::copy(lumped_port_op | std::views::filter(has_R) | std::views::keys,
                    std::back_inserter(ports_with_R));
  if (ports_with_R.empty())
  {
    return;
  }
  // The coupling rates are normalized by the total stored energy 2 U, so omitted without U.
  if (!total_energy)
  {
    RemoveOmittedTable("port-Q.csv");
    return;
  }
  port_Q = TableWithCSVFile(post_dir / "port-Q.csv");
  port_Q->table.reserve(nr_expected_measurement_rows, 1 + ports_with_R.size());
  port_Q->table.insert("idx", "m", -1, 0, PrecIndexCol(solver_t), "");
  for (const auto idx : ports_with_R)
  {
    port_Q->table.insert(fmt::format("Ql_{}", idx), fmt::format("Q_ext[{}]", idx));
    port_Q->table.insert(fmt::format("Kl_{}", idx), fmt::format("κ_ext[{}] (GHz)", idx));
  }
  WriteTable(*port_Q);
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::PrintEigPortQ()
  requires(solver_t == ProblemType::EIGENMODE)
{
  if (!port_Q)
  {
    return;
  }
  port_Q->table["idx"] << row_idx_v;
  for (const auto idx : ports_with_R)
  {
    auto vi = measurement_cache.lumped_port_vi.at(idx);
    port_Q->table[fmt::format("Ql_{}", idx)] << vi.quality_factor.value();
    port_Q->table[fmt::format("Kl_{}", idx)] << vi.mode_port_kappa.value();
  }
  WriteTable(*port_Q);
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::InitializeModeKn()
  requires(solver_t == ProblemType::BOUNDARYMODE)
{
  mode_kn = TableWithCSVFile(post_dir / "mode-kn.csv");
  mode_kn->table.reserve(nr_expected_measurement_rows, 7);
  mode_kn->table.insert("idx", "m", -1, 0, PrecIndexCol(solver_t), "");
  mode_kn->table.insert("kn_re", "Re{kn} (1/m)");
  mode_kn->table.insert("kn_im", "Im{kn} (1/m)");
  mode_kn->table.insert("neff_re", "Re{n_eff}");
  mode_kn->table.insert("neff_im", "Im{n_eff}");
  mode_kn->table.insert("err_back", "Error (Bkwd.)");
  mode_kn->table.insert("err_abs", "Error (Abs.)");
  WriteTable(*mode_kn);
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::PrintModeKn()
  requires(solver_t == ProblemType::BOUNDARYMODE)
{
  if (!mode_kn)
  {
    return;
  }
  mode_kn->table["idx"] << row_idx_v;
  mode_kn->table["kn_re"] << measurement_cache.mode_data.kn.real();
  mode_kn->table["kn_im"] << measurement_cache.mode_data.kn.imag();
  mode_kn->table["neff_re"] << measurement_cache.mode_data.n_eff.real();
  mode_kn->table["neff_im"] << measurement_cache.mode_data.n_eff.imag();
  mode_kn->table["err_back"] << measurement_cache.error_bkwd;
  mode_kn->table["err_abs"] << measurement_cache.error_abs;
  WriteTable(*mode_kn);
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::InitializeModeZ(const std::vector<int> &indices,
                                                bool has_current)
  requires(solver_t == ProblemType::BOUNDARYMODE)
{
  mode_Z = TableWithCSVFile(post_dir / "mode-Z.csv");
  mode_Z->table.insert("idx", "m", -1, 0, PrecIndexCol(solver_t), "");
  for (const auto &idx : indices)
  {
    auto key = [&](auto &&name) { return fmt::format("{}[{}]", name, idx); };
    auto hdr = [&](auto &&name, auto &&unit)
    { return fmt::format("{}[{}] ({})", name, idx, unit); };
    auto re_hdr = [&](auto &&name) { return fmt::format("Re{{{}[{}]}} (Ohm)", name, idx); };
    auto im_hdr = [&](auto &&name) { return fmt::format("Im{{{}[{}]}} (Ohm)", name, idx); };
    mode_Z->table.insert(key("re_Z_PV"), re_hdr("Z_PV"));
    mode_Z->table.insert(key("im_Z_PV"), im_hdr("Z_PV"));
    mode_Z->table.insert(key("L_PV"), hdr("L_PV", "H/m"));
    mode_Z->table.insert(key("C_PV"), hdr("C_PV", "F/m"));
    if (has_current)
    {
      mode_Z->table.insert(key("re_Z_VI"), re_hdr("Z_VI"));
      mode_Z->table.insert(key("im_Z_VI"), im_hdr("Z_VI"));
      mode_Z->table.insert(key("L_VI"), hdr("L_VI", "H/m"));
      mode_Z->table.insert(key("C_VI"), hdr("C_VI", "F/m"));
    }
  }
  WriteTable(*mode_Z);
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::PrintModeZ()
  requires(solver_t == ProblemType::BOUNDARYMODE)
{
  if (!mode_Z || measurement_cache.mode_data.impedance.empty())
  {
    return;
  }
  mode_Z->table["idx"] << row_idx_v;
  // Per-unit-length inductance and capacitance of the line with characteristic impedance Z
  // and propagation constant kₙ = n_eff ω / c₀, from its series impedance i kₙ Z = R + iωL
  // and shunt admittance i kₙ / Z = G + iωC per unit length: L = Re{n_eff Z} / c₀ and C =
  // Re{n_eff / Z} / c₀, which are n_eff Z / c₀ and n_eff / (Z c₀) for a lossless mode.
  const std::complex<double> n_eff = measurement_cache.mode_data.n_eff;
  for (const auto &[idx, result] : measurement_cache.mode_data.impedance)
  {
    const auto port_idx = idx;
    auto s = [&](auto &&name) { return fmt::format("{}[{}]", name, port_idx); };
    if (result.has_impedance)
    {
      mode_Z->table[s("re_Z_PV")] << result.Z0.real();
      mode_Z->table[s("im_Z_PV")] << result.Z0.imag();
      mode_Z->table[s("L_PV")] << (n_eff * result.Z0).real() / electromagnetics::c0_;
      mode_Z->table[s("C_PV")] << (n_eff / result.Z0).real() / electromagnetics::c0_;
    }
    if (result.has_vi_impedance)
    {
      mode_Z->table[s("re_Z_VI")] << result.Z_VI.real();
      mode_Z->table[s("im_Z_VI")] << result.Z_VI.imag();
      mode_Z->table[s("L_VI")] << (n_eff * result.Z_VI).real() / electromagnetics::c0_;
      mode_Z->table[s("C_VI")] << (n_eff / result.Z_VI).real() / electromagnetics::c0_;
    }
  }
  WriteTable(*mode_Z);
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::InitializeModeV(const std::vector<int> &indices)
  requires(solver_t == ProblemType::BOUNDARYMODE)
{
  mode_V = TableWithCSVFile(post_dir / "mode-V.csv");
  mode_V->table.insert("idx", "m", -1, 0, PrecIndexCol(solver_t), "");
  for (const auto &idx : indices)
  {
    mode_V->table.insert(fmt::format("V_re[{}]", idx), fmt::format("Re{{V[{}]}} (V)", idx));
    mode_V->table.insert(fmt::format("V_im[{}]", idx), fmt::format("Im{{V[{}]}} (V)", idx));
  }
  WriteTable(*mode_V);
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::PrintModeV()
  requires(solver_t == ProblemType::BOUNDARYMODE)
{
  if (!mode_V || measurement_cache.mode_data.voltage.empty())
  {
    return;
  }
  mode_V->table["idx"] << row_idx_v;
  for (const auto &[idx, result] : measurement_cache.mode_data.voltage)
  {
    mode_V->table[fmt::format("V_re[{}]", idx)] << result.V.real();
    mode_V->table[fmt::format("V_im[{}]", idx)] << result.V.imag();
  }
  WriteTable(*mode_V);
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::PrintErrorIndicator(
    bool is_root, const ErrorIndicator::SummaryStatistics &indicator_stats)
{
  if (!is_root)
  {
    return;
  }

  TableWithCSVFile error_indicator(post_dir / "error-indicators.csv");
  error_indicator.table.reserve(1, 4);

  error_indicator.table.insert(Column("norm", "Norm") << indicator_stats.norm);
  error_indicator.table.insert(Column("min", "Minimum") << indicator_stats.min);
  error_indicator.table.insert(Column("max", "Maximum") << indicator_stats.max);
  error_indicator.table.insert(Column("mean", "Mean") << indicator_stats.mean);

  error_indicator.WriteFullTableTrunc();
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::InitializeCSVDataCollection(
    const PostOperator<solver_t> &post_op)
{
  if (!Mpi::Root(post_op.fem_op->GetComm()))
  {
    return;
  }
  // Whether U, which normalizes the participations and coupling rates, is available
  // (Measurement::ElectricEnergyNormalization), fixed for the run.
  const bool total_energy = post_op.dom_post_op.HasStoredElectricFieldEnergy();
  InitializeDomainE(post_op.dom_post_op);
  InitializeSurfaceF(post_op.surf_post_op);
  InitializeSurfaceQ(post_op.surf_post_op, total_energy);
  InitializeSurfaceQEdge(post_op.surf_post_op);
  InitializeSurfaceQEdgeLocal(post_op.surf_post_op);

#if defined(MFEM_USE_GSLIB)
  {
    int e_vdim = post_op.E ? post_op.E->Real().VectorDim() : 0;
    int bt_vdim = post_op.Bt_inplane ? post_op.Bt_inplane->Real().VectorDim() : 0;
    int b_vdim = post_op.B ? post_op.B->Real().VectorDim() : 0;
    InitializeProbeE(post_op.interp_op, e_vdim);
    InitializeProbeEn(post_op.interp_op);
    InitializeProbeBt(post_op.interp_op, bt_vdim);
    InitializeProbeB(post_op.interp_op, b_vdim);
  }
#endif
  if constexpr (solver_t == ProblemType::DRIVEN || solver_t == ProblemType::TRANSIENT)
  {
    InitializeSurfaceI(post_op.fem_op->GetSurfaceCurrentOp());
  }
  if constexpr (solver_t == ProblemType::DRIVEN || solver_t == ProblemType::EIGENMODE ||
                solver_t == ProblemType::TRANSIENT)
  {
    InitializePortVI(*post_op.fem_op);
  }
  if constexpr (solver_t == ProblemType::DRIVEN)
  {
    InitializePortS(*post_op.fem_op);
    InitializePortZ(*post_op.fem_op);
    InitializeFloquetPortS(*post_op.fem_op);
  }
  if constexpr (solver_t == ProblemType::DRIVEN || solver_t == ProblemType::EIGENMODE)
  {
    InitializeFarFieldE(post_op.surf_post_op);
  }
  if constexpr (solver_t == ProblemType::DRIVEN)
  {
    InitializeFarFieldRCS(*post_op.fem_op, post_op.surf_post_op);
  }
  if constexpr (solver_t == ProblemType::EIGENMODE)
  {
    InitializeEig(post_op.dom_post_op.HasPML());
    InitializeEigPortEPR(post_op.fem_op->GetLumpedPortOp(), total_energy);
    InitializeEigPortQ(post_op.fem_op->GetLumpedPortOp(), total_energy);
  }
  if constexpr (solver_t == ProblemType::BOUNDARYMODE)
  {
    InitializeModeKn();
    if (post_op.HasImpedancePostprocessing())
    {
      std::vector<int> imp_indices;
      for (const auto &[idx, _] : post_op.impedance_postpro)
      {
        imp_indices.push_back(idx);
      }
      InitializeModeZ(imp_indices, post_op.HasCurrent());
    }
    if (post_op.HasVoltagePostprocessing())
    {
      std::vector<int> vol_indices;
      for (const auto &[idx, _] : post_op.voltage_postpro)
      {
        vol_indices.push_back(idx);
      }
      InitializeModeV(vol_indices);
    }
  }
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::PrintAllCSVData(
    const PostOperator<solver_t> &post_op, const Measurement &non_dim_measurement_cache,
    double idx_value_dimensionful, int step)
{
  if (!Mpi::Root(post_op.fem_op->GetComm()))
  {
    return;
  }
  row_idx_v = idx_value_dimensionful;
  row_i = step;

  // PostOperator acts on a nondimensional measurement cache, we write a dimensional cache.
  measurement_cache = Measurement::Dimensionalize(post_op.units, non_dim_measurement_cache);

  PrintDomainE();
  PrintSurfaceF();
  if (!post_op.FillsInterfaceTablesFromResponseMatrices())
  {
    PrintSurfaceQ();
    PrintSurfaceQEdge();
  }
  PrintSurfaceQEdgeLocal();

#if defined(MFEM_USE_GSLIB)
  {
    int e_vdim = post_op.E ? post_op.E->Real().VectorDim() : 0;
    int bt_vdim = post_op.Bt_inplane ? post_op.Bt_inplane->Real().VectorDim() : 0;
    int b_vdim = post_op.B ? post_op.B->Real().VectorDim() : 0;
    PrintProbeE(post_op.interp_op, e_vdim);
    PrintProbeEn(post_op.interp_op);
    PrintProbeBt(post_op.interp_op, bt_vdim);
    PrintProbeB(post_op.interp_op, b_vdim);
  }
#endif
  if constexpr (solver_t == ProblemType::DRIVEN || solver_t == ProblemType::TRANSIENT)
  {
    PrintSurfaceI(post_op.fem_op->GetSurfaceCurrentOp(), post_op.units);
  }

  if constexpr (solver_t == ProblemType::DRIVEN || solver_t == ProblemType::EIGENMODE ||
                solver_t == ProblemType::TRANSIENT)
  {
    PrintPortVI(post_op.fem_op->GetLumpedPortOp(), post_op.units);
  }
  if constexpr (solver_t == ProblemType::DRIVEN)
  {
    PrintPortS();
    PrintPortZ();
    PrintFloquetPortS();
  }
  if constexpr (solver_t == ProblemType::EIGENMODE || solver_t == ProblemType::DRIVEN)
  {
    PrintFarFieldE(post_op.surf_post_op);
  }
  if constexpr (solver_t == ProblemType::DRIVEN)
  {
    PrintFarFieldRCS(*post_op.fem_op);
  }
  if constexpr (solver_t == ProblemType::EIGENMODE)
  {
    PrintEig();
    PrintEigPortEPR();
    PrintEigPortQ();
  }
  if constexpr (solver_t == ProblemType::BOUNDARYMODE)
  {
    PrintModeKn();
    PrintModeZ();
    PrintModeV();
  }

  MaybeFlushDeferredTables();
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::PrintInterfaceTables(
    const PostOperator<solver_t> &post_op, const Measurement &nondim_measurement_cache,
    double idx_value_dimensionful, int step)
{
  if (!Mpi::Root(post_op.fem_op->GetComm()))
  {
    return;
  }
  row_idx_v = idx_value_dimensionful;
  row_i = step;
  measurement_cache = Measurement::Dimensionalize(post_op.units, nondim_measurement_cache);
  PrintSurfaceQ();
  PrintSurfaceQEdge();
}

template <ProblemType solver_t>
void PostOperatorCSV<solver_t>::MaybeFlushDeferredTables()
{
  // Flush on a step boundary so every table on disk holds the same rows.
  constexpr auto flush_interval = std::chrono::seconds(10);
  if (defer_table_writes &&
      std::chrono::steady_clock::now() - last_deferred_flush >= flush_interval)
  {
    FlushDeferredTables();
  }
}

template <ProblemType solver_t>
PostOperatorCSV<solver_t>::PostOperatorCSV(const config::ProblemData &problem,
                                           const config::SolverData &solver,
                                           const config::BoundaryData &boundaries,
                                           const Units &units,
                                           const fem_op_t<solver_t> &fem_op)
{
  if (!Mpi::Root(fem_op.GetComm()))
  {
    return;
  }

  post_dir = problem.output;

  // Initialize multi-excitation column group index. Only driven or transient support
  // excitations; for other solvers this is default to a single idx=0.
  if constexpr (solver_t == ProblemType::DRIVEN || solver_t == ProblemType::TRANSIENT)
  {
    auto excitation_helper = fem_op.GetPortExcitations();
    ex_idx_v_all.clear();
    ex_idx_v_all.reserve(excitation_helper.Size());
    std::ranges::transform(excitation_helper, std::back_inserter(ex_idx_v_all),
                           [](const auto &pair) { return pair.first; });
    // Default to the first excitation.
    ex_idx_i = 0;
    m_ex_idx = ex_idx_v_all.front();
  }

  // Driven solver: can have non-trivial restart.
  if constexpr (solver_t == ProblemType::DRIVEN)
  {
    nr_expected_measurement_rows = solver.driven.sample_f.size();
    reload_table = (solver.driven.restart != 1);
    defer_table_writes = (solver.driven.adaptive_tol > 0.0);
    last_deferred_flush = std::chrono::steady_clock::now();

    // The uniform sweep solves all excitations at each frequency before the next one.
    row_i = std::size_t(solver.driven.restart - 1) / ex_idx_v_all.size();
    ex_idx_i = std::size_t(solver.driven.restart - 1) % ex_idx_v_all.size();
    m_ex_idx = ex_idx_v_all.at(ex_idx_i);
  }

  // Non-driven solver: get nr_expected_measurement_rows to reserve table space.
  if (solver_t == ProblemType::EIGENMODE)
  {
    nr_expected_measurement_rows = solver.eigenmode.n;
  }
  else if (solver_t == ProblemType::BOUNDARYMODE)
  {
    nr_expected_measurement_rows = solver.boundary_mode.n;
  }
  else if (solver_t == ProblemType::ELECTROSTATIC)
  {
    nr_expected_measurement_rows = solver.electrostatic.n_post;
  }
  else if (solver_t == ProblemType::MAGNETOSTATIC)
  {
    nr_expected_measurement_rows = solver.magnetostatic.n_post;
  }
  else if (solver_t == ProblemType::TRANSIENT)
  {
    // Estimate number for fixed (linear) stepping.
    nr_expected_measurement_rows =
        std::size_t(solver.transient.max_t / solver.transient.delta_t) + 1;
  }
}

template <ProblemType solver_t>
PostOperatorCSV<solver_t>::PostOperatorCSV(const IoData &iodata,
                                           const fem_op_t<solver_t> &fem_op)
  : PostOperatorCSV(iodata.problem, iodata.solver, iodata.boundaries, iodata.units, fem_op)
{
}

// Explicit template instantiation.
template class PostOperatorCSV<ProblemType::DRIVEN>;
template class PostOperatorCSV<ProblemType::EIGENMODE>;
template class PostOperatorCSV<ProblemType::ELECTROSTATIC>;
template class PostOperatorCSV<ProblemType::MAGNETOSTATIC>;
template class PostOperatorCSV<ProblemType::TRANSIENT>;
template class PostOperatorCSV<ProblemType::BOUNDARYMODE>;
}  // namespace palace
