// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "portexcitations.hpp"

#include "currentdipoleoperator.hpp"
#include "floquetportoperator.hpp"
#include "lumpedportoperator.hpp"
#include "planewaveoperator.hpp"
#include "surfacecurrentoperator.hpp"
#include "waveportoperator.hpp"

#include <cmath>
#include <numbers>
#include <fmt/format.h>
#include <fmt/ranges.h>
#include <nlohmann/json.hpp>

namespace palace
{

std::complex<double> ExcitationWeight(double amplitude, double phase_deg)
{
  // Reduce the phase to [0, 360). A negative remainder too small to change 360 is a zero
  // phase.
  double phi = std::fmod(phase_deg, 360.0);
  if (phi < 0.0)
  {
    phi += 360.0;
  }
  if (phi >= 360.0)
  {
    phi = 0.0;
  }

  // Exact values for multiples of 90 degrees.
  const double quarter_turns = phi / 90.0;
  if (quarter_turns == std::floor(quarter_turns))
  {
    switch (static_cast<int>(quarter_turns))
    {
      case 0:
        return {amplitude, 0.0};
      case 1:
        return {0.0, amplitude};
      case 2:
        return {-amplitude, 0.0};
      case 3:
        return {0.0, -amplitude};
    }
  }
  return std::polar(amplitude, phi * std::numbers::pi / 180.0);
}

[[nodiscard]] std::string PortExcitations::FmtLog() const
{
  fmt::memory_buffer buf{};
  auto out = fmt::appender{buf};

  int i = 1;
  for (const auto &[idx, ex] : excitations)
  {
    fmt::format_to(out, "Excitation{} with index {:d} has contributions from:\n",
                   (Size() > 1) ? fmt::format(" {:d}/{:d}", i, Size()) : "", idx);
    if (!ex.lumped_port.empty())
    {
      fmt::format_to(out, " Lumped port{} {:2d}\n", (ex.lumped_port.size() > 1) ? "s" : "",
                     fmt::join(ex.lumped_port, " "));
    }
    if (!ex.wave_port.empty())
    {
      fmt::format_to(out, " Wave port{} {:2d}\n", (ex.wave_port.size() > 1) ? "s" : "",
                     fmt::join(ex.wave_port, " "));
    }
    if (!ex.floquet_port.empty())
    {
      fmt::format_to(out, " Floquet port{} {:2d}\n",
                     (ex.floquet_port.size() > 1) ? "s" : "",
                     fmt::join(ex.floquet_port, " "));
    }
    if (!ex.current_port.empty())
    {
      fmt::format_to(out, " Surface current port{} {:2d}\n",
                     (ex.current_port.size() > 1) ? "s" : "",
                     fmt::join(ex.current_port, " "));
    }
    if (!ex.current_dipole.empty())
    {
      fmt::format_to(out, " Current dipole{} {:2d}\n",
                     (ex.current_dipole.size() > 1) ? "s" : "",
                     fmt::join(ex.current_dipole, " "));
    }
    if (!ex.plane_wave.empty())
    {
      fmt::format_to(out, " Plane wave{} {:2d}\n", (ex.plane_wave.size() > 1) ? "s" : "",
                     fmt::join(ex.plane_wave, " "));
    }
    i++;
  }
  return fmt::to_string(buf);
}

void to_json(nlohmann::json &j, const PortExcitations::SingleExcitationSpec &p)
{
  j = nlohmann::json{
      {"LumpedPort", p.lumped_port},       {"WavePort", p.wave_port},
      {"FloquetPort", p.floquet_port},     {"SurfaceCurrent", p.current_port},
      {"CurrentDipole", p.current_dipole}, {"PlaneWave", p.plane_wave}};
}

void from_json(const nlohmann::json &j, PortExcitations::SingleExcitationSpec &p)
{
  j.at("LumpedPort").get_to(p.lumped_port);
  j.at("WavePort").get_to(p.wave_port);
  j.at("FloquetPort").get_to(p.floquet_port);
  j.at("SurfaceCurrent").get_to(p.current_port);
  j.at("CurrentDipole").get_to(p.current_dipole);
  if (j.contains("PlaneWave"))
  {
    j.at("PlaneWave").get_to(p.plane_wave);
  }
}

void to_json(nlohmann::json &j, const PortExcitations &p)
{
  j = nlohmann::json{p.excitations};
}

void from_json(const nlohmann::json &j, PortExcitations &p)
{
  j.get_to(p.excitations);
}

PortExcitations::PortExcitations(const LumpedPortOperator &lumped_port_op,
                                 const WavePortOperator &wave_port_op,
                                 const FloquetPortOperator &floquet_port_op,
                                 const SurfaceCurrentOperator &surf_j_op,
                                 const CurrentDipoleOperator &dipole_op,
                                 const PlaneWaveOperator &plane_wave_op)
{
  for (const auto &[idx, port] : lumped_port_op)
  {
    if (!port.HasExcitation())
    {
      continue;
    }
    excitations.try_emplace(port.excitation, SingleExcitationSpec{});  // If not present
    excitations.at(port.excitation).lumped_port.push_back(idx);
  }
  for (const auto &[idx, port] : wave_port_op)
  {
    if (!port.HasExcitation())
    {
      continue;
    }
    excitations.try_emplace(port.excitation, SingleExcitationSpec{});
    excitations.at(port.excitation).wave_port.push_back(idx);
  }
  for (const auto &[idx, port] : floquet_port_op)
  {
    if (!port.HasExcitation())
    {
      continue;
    }
    excitations.try_emplace(port.excitation, SingleExcitationSpec{});
    excitations.at(port.excitation).floquet_port.push_back(idx);
  }

  // Plane waves are always excited, in the excitation of their "Excitation" (at most one
  // plane wave each).
  for (const auto &[idx, src] : plane_wave_op)
  {
    excitations.try_emplace(src.excitation, SingleExcitationSpec{});
    excitations.at(src.excitation).plane_wave.push_back(idx);
  }

  // Surface currents are always excited. Add them to all single existing excitations.
  std::vector<int> current_port_idx;
  for (const auto &[idx, port] : surf_j_op)
  {
    current_port_idx.push_back(idx);
  }
  if (!current_port_idx.empty())
  {
    if (excitations.empty())
    {
      excitations.try_emplace(1, SingleExcitationSpec{});
    }
    for (auto &[ex_idx, ex_spec] : excitations)
    {
      ex_spec.current_port = current_port_idx;
    }
  }

  // Current dipoles are always excited. Add them to all existing excitations.
  std::vector<int> current_dipole_idx;
  for (const auto &[idx, dipole] : dipole_op)
  {
    current_dipole_idx.push_back(idx);
  }
  if (!current_dipole_idx.empty())
  {
    if (excitations.empty())
    {
      excitations.try_emplace(1, SingleExcitationSpec{});
    }
    for (auto &[ex_idx, ex_spec] : excitations)
    {
      ex_spec.current_dipole = current_dipole_idx;
    }
  }
};

}  // namespace palace
