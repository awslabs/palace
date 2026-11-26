// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_PORT_EXCITATION_MANAGER_HPP
#define PALACE_MODELS_PORT_EXCITATION_MANAGER_HPP

#include <algorithm>
#include <complex>
#include <map>
#include <vector>
#include <nlohmann/json_fwd.hpp>

namespace palace
{
class FloquetPortOperator;
class LumpedPortOperator;
class WavePortOperator;
class SurfaceCurrentOperator;
class CurrentDipoleOperator;
class PlaneWaveOperator;

// Complex weight a = A exp(i φ) on the unit-power incident wave of an excited port, for an
// amplitude A and a phase φ in degrees (e^{iωt} convention). The phase is reduced modulo
// 360 degrees, and for exact multiples of 90 degrees the result is exactly A{1, i, -1, -i},
// without round-off in the zero real or imaginary part, so a weight that is real in exact
// arithmetic is also real in floating point.
[[nodiscard]] std::complex<double> ExcitationWeight(double amplitude, double phase_deg);

// Small helper class to collect data of what (lumped / wave / surface current / current
// dipole) sources are excited in driven and transient simulation, as stored in space_op;
// Manages indices.

enum class PortType : std::uint8_t
{
  LumpedPort = 0,
  WavePort = 1,
  FloquetPort = 2,
  CurrentPort = 3,
  CurrentDipole = 4,
  Undefined = 5
};

class PortExcitations
{
public:
  struct SingleExcitationSpec
  {
    std::vector<int> lumped_port = {};
    std::vector<int> wave_port = {};
    std::vector<int> floquet_port = {};
    std::vector<int> current_port = {};
    std::vector<int> current_dipole = {};
    std::vector<int> plane_wave = {};

    auto FlattenPortIndices() const
    {
      std::vector<int> out;
      out.insert(out.end(), lumped_port.cbegin(), lumped_port.cend());
      out.insert(out.end(), wave_port.cbegin(), wave_port.cend());
      out.insert(out.end(), floquet_port.cbegin(), floquet_port.cend());
      out.insert(out.end(), current_port.cbegin(), current_port.cend());
      out.insert(out.end(), current_dipole.cbegin(), current_dipole.cend());
      out.insert(out.end(), plane_wave.cbegin(), plane_wave.cend());
      return out;
    }

    // Only a single plane wave is excited, without any port.
    bool IsPlaneWaveOnly() const
    {
      return plane_wave.size() == 1 && lumped_port.empty() && wave_port.empty() &&
             floquet_port.empty() && current_port.empty() && current_dipole.empty();
    }

    // Only a single port is excited.
    std::tuple<bool, PortType, int> IsSimple() const
    {
      auto n_lumped = lumped_port.size();
      auto n_wave = wave_port.size();
      auto n_floquet = floquet_port.size();
      auto n_current = current_port.size();
      auto n_dipole = current_dipole.size();
      auto n_total =
          n_lumped + n_wave + n_floquet + n_current + n_dipole + plane_wave.size();

      if (n_total != 1)
      {
        return std::make_tuple(false, PortType::Undefined, 0);
      }
      if (n_lumped == 1)
      {
        return std::make_tuple(true, PortType::LumpedPort, lumped_port.at(0));
      }
      else if (n_wave == 1)
      {
        return std::make_tuple(true, PortType::WavePort, wave_port.at(0));
      }
      else if (n_floquet == 1)
      {
        return std::make_tuple(true, PortType::FloquetPort, floquet_port.at(0));
      }
      else if (n_current == 1)
      {
        return std::make_tuple(true, PortType::CurrentPort, current_port.at(0));
      }
      else if (n_dipole == 1)
      {
        return std::make_tuple(true, PortType::CurrentDipole, current_dipole.at(0));
      }
      return std::make_tuple(false, PortType::Undefined, 0);
    }
  };

  std::map<int, SingleExcitationSpec> excitations = {};

  auto begin() { return excitations.begin(); }
  auto end() { return excitations.end(); }
  auto begin() const { return excitations.begin(); }
  auto end() const { return excitations.end(); }

  PortExcitations(const LumpedPortOperator &lumped_port_op,
                  const WavePortOperator &wave_port_op,
                  const FloquetPortOperator &floquet_port_op,
                  const SurfaceCurrentOperator &surf_j_op,
                  const CurrentDipoleOperator &dipole_op,
                  const PlaneWaveOperator &plane_wave_op);

  [[nodiscard]] int MaxIdx() const
  {
    // Map is stored order by key so max key is last item.
    return excitations.empty() ? 0 : std::next(std::rend(excitations))->first;
  }
  [[nodiscard]] auto Size() const { return excitations.size(); }
  [[nodiscard]] auto Empty() const { return excitations.empty(); }

  [[nodiscard]] std::string FmtLog() const;

  // Single Simple (only 1 port per excitation) Excitation.
  [[nodiscard]] std::tuple<bool, int, PortType, int> IsSingleSimple() const
  {
    if (Size() == 1)
    {
      const auto &[ex_idx, ex_spec] = *excitations.begin();
      const auto [is_simple, port_type, port_idx] = ex_spec.IsSimple();
      if (is_simple)
      {
        return std::make_tuple(true, ex_idx, port_type, port_idx);
      }
    }
    return std::make_tuple(false, 0, PortType::Undefined, 0);
  }

  // S-parameters need one power-normalized port source per excitation, not an impressed
  // current or a combination of sources. Measurement and CSV setup both use this check, so
  // an excitation without S-parameters writes none.
  [[nodiscard]] bool HasSParameters() const
  {
    return !Empty() && std::all_of(excitations.begin(), excitations.end(),
                                   [](const auto &ex)
                                   {
                                     const auto [simple, type, idx] = ex.second.IsSimple();
                                     return simple && (type == PortType::LumpedPort ||
                                                       type == PortType::WavePort ||
                                                       type == PortType::FloquetPort);
                                   });
  }

  // The Floquet port S-parameters are also defined for the excitations of a single plane
  // wave, normalized to the incident plane wave.
  [[nodiscard]] bool HasFloquetPortSParameters() const
  {
    return !Empty() && std::all_of(excitations.begin(), excitations.end(),
                                   [](const auto &ex)
                                   {
                                     const auto [simple, type, idx] = ex.second.IsSimple();
                                     return ex.second.IsPlaneWaveOnly() ||
                                            (simple && (type == PortType::LumpedPort ||
                                                        type == PortType::WavePort ||
                                                        type == PortType::FloquetPort));
                                   });
  }

  // Multiple Simple (only 1 port per excitation) Excitation.
  [[nodiscard]] bool IsMultipleSimple() const
  {
    return std::all_of(excitations.begin(), excitations.end(),
                       [](const auto &ex) { return std::get<0>(ex.second.IsSimple()); });
  }
};

void to_json(nlohmann::json &j, const PortExcitations::SingleExcitationSpec &p);

void from_json(const nlohmann::json &j, PortExcitations::SingleExcitationSpec &p);

void to_json(nlohmann::json &j, const PortExcitations &p);

void from_json(const nlohmann::json &j, PortExcitations &p);

}  // namespace palace

#endif  // PALACE_MODELS_PORT_EXCITATION_MANAGER_HPP
