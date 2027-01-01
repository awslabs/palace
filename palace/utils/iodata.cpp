// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "iodata.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <numbers>
#include <optional>
#include <regex>
#include <set>
#include <sstream>
#include <stack>
#include <string>
#include <string_view>
#include <fmt/format.h>
#include <fmt/ranges.h>
#include <mfem.hpp>
#include <nlohmann/json.hpp>
#include "fem/bilinearform.hpp"
#include "fem/integrator.hpp"
#include "linalg/strumpack.hpp"
#include "models/portexcitations.hpp"
#include "utils/communication.hpp"
#include "utils/enum_string.hpp"
#include "utils/geodata.hpp"
#include "utils/jsonschema.hpp"
#include "utils/permittivitymodel.hpp"

namespace palace
{

std::string Sha256Hex(const std::string &text);  // models/surfaceresponseidentification.hpp

std::stringstream PreprocessFile(const char *filename, std::string *sha256)
{
  // Read configuration file into memory and return as a stringstream.
  std::string file;
  {
    std::ifstream fi(filename);
    std::stringstream buf;
    if (!fi.is_open())
    {
      MFEM_ABORT("Unable to open configuration file \"" << filename << "\"!");
    }
    buf << fi.rdbuf();
    fi.close();
    file = buf.str();
  }
  if (sha256)
  {
    *sha256 = Sha256Hex(file);
  }

  // Strip C and C++ style comments (//, /* */) using regex. Correctly handles comments
  // within strings and escaped comment markers (see tinyurl.com/2s3n8dkr). An alternative
  // for the middle line is: R"(|(\/\*([^*]|[\r\n]|(\*+([^*\/]|[\r\n])))*\*+\/))", but this
  // seems to sometimes lead to issues with std::regex_replace for long files.
  {
    std::regex rgx(R"((([\"'])(?:(?=(\\?))\3.)*?\2))"
                   R"(|(\/\*(.|[\r\n])*?\*\/))"
                   R"(|(\/\/.*))");
    file = std::regex_replace(file, rgx, "$1");
  }

  // Also strip whitespace.
  {
    std::regex rgx(R"((([\"'])(?:(?=(\\?))\3.)*?\2))"
                   R"(|(\s+))");
    file = std::regex_replace(file, rgx, "$1");
  }

  // Also strip erroneous trailing commas.
  {
    std::regex rgx(R"((([\"'])(?:(?=(\\?))\3.)*?\2))"
                   R"(|,+(?=\s*?[\}\]]))");
    file = std::regex_replace(file, rgx, "$1");
  }

  // Perform integer range expansion for arrays ([a - b, c] = [a-b,c] =
  // [a,a+1,...,b-1,b,c]). The whole file is now one line and arrays have no spaces after
  // whitespace stripping.
  std::stringstream output;
  auto RangeExpand = [](std::string_view str) -> std::string
  {
    // Handle the given string which is only numeric with possible hyphens.
    if (str.empty())
    {
      return "";
    }
    int num;
    auto [ptr, ec] = std::from_chars(str.data(), str.data() + str.length(), num);
    MFEM_VERIFY(
        ec == std::errc(),
        "Invalid integer conversion in range expansion"
            << (ec == std::errc::result_out_of_range ? " (integer out of range)!" : "!"));
    if (ptr == str.data() + str.length())
    {
      return std::string(str);
    }
    // Range specified, expand the bounds.
    int num2;
    auto [ptr2, ec2] = std::from_chars(ptr + 1, str.data() + str.length(), num2);
    MFEM_VERIFY(
        ec2 == std::errc(),
        "Invalid integer conversion in range expansion"
            << (ec2 == std::errc::result_out_of_range ? " (integer out of range)!" : "!"));
    std::string rng;
    while (num < num2)
    {
      rng += std::to_string(num++) + ",";
    }
    rng += std::to_string(num);
    return rng;
  };
  {
    const std::string range_vals = "-0123456789,";
    auto start = file.begin();
    bool inside = false;
    for (auto it = start; it != file.end(); ++it)
    {
      if (*it == '"')
      {
        // Skip string literals: brackets inside strings (e.g. file paths) are not arrays. A
        // quote also ends any candidate array, which then passes through unexpanded.
        inside = false;
        while (++it != file.end() && *it != '"')
        {
          if (*it == '\\' && it + 1 != file.end())
          {
            ++it;
          }
        }
        if (it == file.end())
        {
          break;
        }
      }
      else if (inside)
      {
        if (*it == ']')
        {
          // Apply integer range expansion (as needed) to the array, which includes only
          // digits, commas, and '-'. Exclude the outer square brackets.
          std::string_view str(file.data() + (start - file.cbegin() + 1), it - start - 1);
          std::size_t s = 0, pos;
          output << '[';
          while ((pos = str.find(',', s)) != std::string::npos)
          {
            output << RangeExpand(str.substr(s, pos - s)) << ',';
            s = pos + 1;
          }
          output << RangeExpand(str.substr(s)) << ']';
          start = it + 1;
          inside = false;
        }
        else if (*it == '[')
        {
          output << std::string(start, it);
          start = it;
        }
        else if (range_vals.find(*it) == std::string::npos)
        {
          output << std::string(start, it);
          start = it;
          inside = false;
        }
      }
      else if (*it == '[')
      {
        output << std::string(start, it);
        start = it;
        inside = true;
      }
    }
    output << std::string(start, file.end());
  }
  return output;
}

using json = nlohmann::json;

IoData::IoData(const Units &units) : units(units), init(false)
{
  fem::DefaultIntegrationOrder::p_trial = -1;
}

json IoData::Parse(const char *filename, std::string *sha256)
{
  // Open configuration file and preprocess: strip whitespace, comments, and expand integer
  // ranges.
  std::stringstream buffer = PreprocessFile(filename, sha256);

  // Parse the configuration file. Use a callback function to detect and throw errors for
  // duplicate keys.
  json config;
  std::stack<std::set<json>> parse_stack;
  json::parser_callback_t check_duplicate_keys =
      [&](int, json::parse_event_t event, json &parsed)
  {
    switch (event)
    {
      case json::parse_event_t::object_start:
        parse_stack.push(std::set<json>());
        break;
      case json::parse_event_t::object_end:
        parse_stack.pop();
        break;
      case json::parse_event_t::key:
        {
          const auto result = parse_stack.top().insert(parsed);
          if (!result.second)
          {
            MFEM_ABORT("Error parsing configuration file!\nDuplicate key "
                       << parsed << " was already seen in this object!");
            return false;
          }
        }
        break;
      default:
        break;
    }
    return true;
  };
  try
  {
    config = json::parse(buffer, check_duplicate_keys);
  }
  catch (json::parse_error &e)
  {
    MFEM_ABORT("Error parsing configuration file!\n  " << e.what());
  }
  return config;
}

void IoData::Validate(const json &config)
{
  std::string err = ValidateConfig(config);
  if (!err.empty())
  {
    Mpi::Warning("{}", err);
    std::cout << std::flush;  // Flush before abort to avoid clipping the error message
    Mpi::Barrier();
    MFEM_ABORT("Configuration file validation failed!");
  }
}

json IoData::ParseAndValidate(const char *filename)
{
  json config = Parse(filename);
  Validate(config);
  return config;
}

IoData::IoData(const nlohmann::json &config, bool print) : units(1.0, 1.0), init(false)
{
  if (print)
  {
    Mpi::Print("\n{}\n", config.dump(2));
  }

  // Set up configuration option data structures.
  auto problem_it = config.find("Problem");
  MFEM_VERIFY(problem_it != config.end(),
              "\"Problem\" must be specified in the configuration file!");
  problem = config::ProblemData(*problem_it);
  auto model_it = config.find("Model");
  MFEM_VERIFY(model_it != config.end(),
              "\"Model\" must be specified in the configuration file!");
  model = config::ModelData(*model_it);
  auto domains_it = config.find("Domains");
  MFEM_VERIFY(domains_it != config.end(),
              "\"Domains\" must be specified in the configuration file!");
  domains = config::DomainData(*domains_it);
  auto boundaries_it = config.find("Boundaries");
  MFEM_VERIFY(boundaries_it != config.end(),
              "\"Boundaries\" must be specified in the configuration file!");
  boundaries = config::BoundaryData(*boundaries_it, domains.plane_wave);
  if (auto pml_it = boundaries_it->find("PML"); pml_it != boundaries_it->end())
  {
    // The entries of the PML extruded from boundaries are the last PML blocks.
    MFEM_VERIFY(pml_it->is_array(),
                "config[\"Boundaries\"][\"PML\"] should specify an array of entries in the "
                "configuration file!");
    for (std::size_t i = 0; i < pml_it->size(); i++)
    {
      domains.pml.emplace_back((*pml_it)[i], true).extrusion.entry = static_cast<int>(i);
    }
  }
  if (auto err = config::Validate(boundaries, domains.plane_wave))
  {
    MFEM_ABORT("Configuration file validation failed!\n  " << *err);
  }
  if (auto solver_it = config.find("Solver"); solver_it != config.end())
  {
    solver = config::SolverData(*solver_it);
  }
  if (auto sensitivity_it = config.find("Sensitivity"); sensitivity_it != config.end())
  {
    sensitivity = config::SensitivityData(*sensitivity_it);
  }

  // Check for unsupported sections. Work on a copy since we don't own the input.
  {
    json remaining = config;
    remaining.erase("Problem");
    remaining.erase("Model");
    remaining.erase("Domains");
    remaining.erase("Boundaries");
    remaining.erase("Solver");
    remaining.erase("Sensitivity");
    MFEM_VERIFY(remaining.empty(), "Found an unsupported configuration file section!\n"
                                       << remaining.dump(2));
  }

  // Check compatibility of configuration file and problem type.
  CheckConfiguration();
}

IoData::IoData(const char *filename, bool print) : IoData(ParseAndValidate(filename), print)
{
}

void IoData::WarnPermittivityModelDefects() const
{
  // Typed permittivity terms are passive by construction. A PoleResidue term may not be,
  // which is allowed (a fit may only be meant for the requested frequencies), but warned.
  // Two separate conditions are stated: gain of the whole response of the material, and
  // that its PoleResidue terms specify no stored energy (which is not gain).
  // Magnetostatics does not use the permittivity, so there is nothing to warn about.
  // Electrostatics uses the static permittivity, with no stored energy of the harmonic
  // polarization.
  if (problem.type == ProblemType::MAGNETOSTATIC)
  {
    return;
  }
  std::optional<std::pair<double, double>> band;  // GHz
  switch (problem.type)
  {
    case ProblemType::DRIVEN:
      if (!solver.driven.sample_f.empty())
      {
        const auto [lo, hi] = std::minmax_element(solver.driven.sample_f.begin(),
                                                  solver.driven.sample_f.end());
        band = {*lo, *hi};
      }
      break;
    case ProblemType::EIGENMODE:
      band = {solver.eigenmode.target, solver.eigenmode.target_upper};
      break;
    case ProblemType::BOUNDARYMODE:
      band = {solver.boundary_mode.freq, solver.boundary_mode.freq};
      break;
    case ProblemType::ELECTROSTATIC:
      band = {0.0, 0.0};
      break;
    default:
      break;
  }
  constexpr double angular_to_ghz = 1.0 / (2.0 * std::numbers::pi * 1.0e9);
  auto describe = [&](const std::vector<permittivity::FrequencyInterval> &intervals)
  {
    std::string str;
    bool overlap = false;
    for (const auto &interval : intervals)
    {
      const double lo = interval.lower * angular_to_ghz,
                   hi = interval.upper * angular_to_ghz;
      str += str.empty() ? "" : ", ";
      str += (lo == 0.0 && std::isinf(hi)) ? "at every frequency"
             : (lo == 0.0)                 ? fmt::format("below {:.6g} GHz", hi)
             : std::isinf(hi)              ? fmt::format("above {:.6g} GHz", lo)
                                           : fmt::format("{:.6g} to {:.6g} GHz", lo, hi);
      overlap = overlap || (band && lo <= band->second && hi >= band->first);
    }
    if (band)
    {
      str += overlap ? fmt::format(", overlapping the requested {:.6g} to {:.6g} GHz",
                                   band->first, band->second)
                     : fmt::format(", outside the requested {:.6g} to {:.6g} GHz",
                                   band->first, band->second);
    }
    return str;
  };
  for (std::size_t i = 0; i < domains.materials.size(); i++)
  {
    const auto &material = domains.materials[i];
    if (permittivity::IsPassiveByConstruction(material.permittivity_terms))
    {
      continue;
    }
    const auto defects =
        permittivity::FindDefects(material.epsilon_r.s[0], material.permittivity_terms);
    if (!defects.gain.empty())
    {
      Mpi::Warning("The frequency-dependent Permittivity of material {:d} (attributes {}) "
                   "has gain, a negative dissipated power, {}!\nThe field solve uses the "
                   "model as given; a fit may only be meant for some frequencies.\n",
                   i + 1, material.attributes, describe(defects.gain));
    }
    if (problem.type == ProblemType::ELECTROSTATIC)
    {
      continue;
    }
    // A property of the configured model. The solver decides the omitted outputs for the
    // materials on its mesh and lists them; this diagnosis can only state the condition.
    if (!permittivity::HasStoredEnergy(material.permittivity_terms))
    {
      Mpi::Warning("The PoleResidue terms of the frequency-dependent Permittivity of "
                   "material {:d} (attributes {}) specify its susceptibility but no "
                   "stored-energy realization. If this material is on the mesh, Palace "
                   "does not report the electric energy of the regions with it, nor the "
                   "outputs normalized by it; the runtime warning lists the actual "
                   "omissions. The field solve is unaffected. Use Drude, Debye, or Lorentz "
                   "terms where the stored energy is needed.\n",
                   i + 1, material.attributes);
    }
  }
}

void IoData::CheckConfiguration()
{
  // The surface-response product (the correction, and the interface postprocessing it
  // builds on: edge, local edge and partitioned energies, the recovered flux, ownership and
  // regions) integrates Re{ε} on our coefficient path, recovers D = ε E with the static
  // permittivity, and applies a library made at one static permittivity: a
  // frequency-dependent "Permittivity" (Palace 0.20.0) is refused with every key of it,
  // for every problem type, in this version (decision 2383, ruling Q1; v1/PARKED.md).
  // RefuseSurfaceResponseKeys(Refuse) calls Refuse(set, key) for every key of the product.
  auto RefuseSurfaceResponseKeys = [this](const auto &Refuse)
  {
    Refuse(solver.surface_response_correction.has_value(), "SurfaceResponseCorrection");
    Refuse(solver.electrostatic.response_correction.has_value(),
           "Electrostatic.ResponseCorrection");
    for (const auto &[idx, data] : boundaries.postpro.dielectric)
    {
      const std::string entry = "Dielectric[" + std::to_string(idx) + "].";
      // SaveLocalEdgeEnergy writes the table LocalizeEdgeEnergy computes (which requires
      // EdgeDistances): the more specific key is named first.
      Refuse(data.localize_edge_energy, entry + "LocalizeEdgeEnergy");
      Refuse(!data.edge_distances.empty(), entry + "EdgeDistances");
      Refuse(data.flux_recovery, entry + "FluxRecovery");
      Refuse(!data.ownership_data_file.empty() || data.ownership_group >= 0 ||
                 data.ownership_slot >= 0,
             entry + "Ownership");
      Refuse(data.ownership_quadrature_order > 0, entry + "OwnershipQuadratureOrder");
      Refuse(data.region.has_value(), entry + "Region");
    }
  };
  if (const auto fd_material = std::find_if(
          domains.materials.begin(), domains.materials.end(), [](const auto &material)
          { return material.HasFrequencyDependentPermittivity(); });
      fd_material != domains.materials.end())
  {
    const auto material = std::distance(domains.materials.begin(), fd_material) + 1;
    auto Refuse = [material](bool set, const std::string &key)
    {
      MFEM_VERIFY(!set, "\"" << key
                             << "\" supports frequency-independent permittivities only in "
                                "this version: material "
                             << material
                             << " has a frequency-dependent \"Permittivity\" (Palace "
                                "0.20.0); give its constant value, or remove \""
                             << key << "\"!");
    };
    RefuseSurfaceResponseKeys(Refuse);
  }
  // The same keys with a PML (#1048): the correction is not validated with PML regions (the
  // library knows none, and the normalization leaves the PML energy out); a configuration
  // with a PML and none of these keys runs as Palace's (decision 2433, ruling Q1).
  if (!domains.pml.empty())
  {
    const auto &pml = domains.pml.front();
    const std::string pml_leaf =
        pml.IsExtruded() ? "Boundaries.PML[" + std::to_string(pml.extrusion.entry) + "]"
                         : std::string("Domains.PML[0]");
    auto Refuse = [&pml_leaf](bool set, const std::string &key)
    {
      MFEM_VERIFY(!set, "\"" << key
                             << "\" is not validated with PML regions in this version (the "
                                "surface-participation correction and its interface "
                                "post-processing): the configuration has \""
                             << pml_leaf << "\"; remove \"" << key << "\" or the PML!");
    };
    RefuseSurfaceResponseKeys(Refuse);
  }
  // The same keys with a plane-wave excitation (#1212): the recovered flux and the
  // corrected fields would be those of the scattered field, not of the total field, and the
  // library knows no incident field; a configuration with a plane wave and none of these
  // keys runs as Palace's (ruling SY10-R2; v1/PARKED.md).
  if (!domains.plane_wave.empty())
  {
    auto Refuse = [](bool set, const std::string &key)
    {
      MFEM_VERIFY(!set, "\"" << key
                             << "\" is not validated with plane-wave excitations in this "
                                "version (the surface-participation correction and its "
                                "interface post-processing): the configuration has "
                                "\"Domains.PlaneWave[0]\"; remove \""
                             << key << "\" or the plane wave!");
    };
    RefuseSurfaceResponseKeys(Refuse);
  }
  // The self-consistent corrected eigenmode solve has no divergence-free projection of its
  // own: the projection takes the mass of the raw problem, without the response terms, and
  // would approximate the corrected problem without notice.
  MFEM_VERIFY(
      problem.type != ProblemType::EIGENMODE || !solver.surface_response_correction ||
          !solver.surface_response_correction->IncludesSelfConsistent() ||
          solver.linear.divfree_max_it <= 0,
      "A self-consistent \"SurfaceResponseCorrection\" (\"CorrectionMode\": "
      "\"SelfConsistent\" or \"Both\") of an eigenmode problem has no "
      "divergence-free projection of its own in this version (the projection of the "
      "raw problem would approximate the corrected one without notice): set "
      "\"Solver\": {\"Linear\": {\"DivFreeMaxIts\": 0}}, or use "
      "\"PostprocessOnly\"!");
  MFEM_VERIFY(problem.type == ProblemType::ELECTROSTATIC ||
                  boundaries.prescribed_potential.empty(),
              "\"PrescribedPotential\" boundary conditions are only supported for "
              "electrostatic simulations!");
  MFEM_VERIFY(!solver.electrostatic.response_matrix ||
                  !boundaries.prescribed_potential.empty(),
              "Electrostatic \"ResponseMatrix\" requires \"PrescribedPotential\" basis "
              "excitations!");
  MFEM_VERIFY(!solver.electrostatic.aggregate_response_matrix ||
                  solver.electrostatic.response_matrix,
              "Electrostatic \"AggregateResponseMatrix\" requires \"ResponseMatrix\"!");
  MFEM_VERIFY(!solver.electrostatic.cell_matrix || solver.electrostatic.response_matrix,
              "Electrostatic \"CellMatrix\" requires \"ResponseMatrix\"!");
  MFEM_VERIFY(
      !solver.electrostatic.response_matrix ||
          std::any_of(boundaries.postpro.dielectric.begin(),
                      boundaries.postpro.dielectric.end(),
                      [](const auto &entry) { return entry.second.localize_edge_energy; }),
      "Electrostatic \"ResponseMatrix\" requires at least one interface dielectric with "
      "\"LocalizeEdgeEnergy\" enabled!");
  MFEM_VERIFY(!solver.electrostatic.response_correction ||
                  problem.type == ProblemType::ELECTROSTATIC,
              "Electrostatic \"ResponseCorrection\" is only supported for electrostatic "
              "simulations!");
  // The 2 pi r measure is carried by the libCEED geometry factors and the electrostatic
  // surface post-processing only; lumped-port areas, port voltage / current line
  // integrals and the wave-port / far-field integrals are not weighted.
  MFEM_VERIFY(!model.axisymmetric || problem.type == ProblemType::ELECTROSTATIC,
              "\"Model.Axisymmetric\" is only supported for electrostatic simulations!");
  MFEM_VERIFY(!solver.surface_response_correction || problem.type == ProblemType::DRIVEN ||
                  problem.type == ProblemType::EIGENMODE ||
                  problem.type == ProblemType::BOUNDARYMODE,
              "\"SurfaceResponseCorrection\" is only supported for driven, eigenmode, "
              "and boundary mode simulations!");
  MFEM_VERIFY(!solver.surface_response_correction ||
                  solver.surface_response_correction->IsAutomatic(),
              "Maxwell \"SurfaceResponseCorrection\" requires automatic fabrication-"
              "process library matching!");
  // Identification v2's corrected driven points name a driven sweep's samples.
  MFEM_VERIFY(!solver.surface_response_correction ||
                  solver.surface_response_correction->corrected_frequencies.empty() ||
                  problem.type == ProblemType::DRIVEN,
              "Response-correction \"CorrectedFrequencies\" names the points of a driven "
              "sweep: it is refused for any other problem type!");
  // The v1 default path (CUT-PLAN step 5d): the 2D boundary-mode correction and the
  // cracked sheets of the metal laws other than the perfect conductor and the impedance
  // (Ls) sheet are parked developer options.
  if (solver.surface_response_correction && problem.type == ProblemType::BOUNDARYMODE)
  {
    config::RequireDeveloperOption(*solver.surface_response_correction,
                                   "on a BoundaryMode problem (the 2D boundary-mode "
                                   "correction)");
  }
  for (auto *response :
       {solver.electrostatic.response_correction
            ? &*solver.electrostatic.response_correction
            : nullptr,
        solver.surface_response_correction ? &*solver.surface_response_correction
                                           : nullptr})
  {
    const auto Cracked = [](const auto &data) { return data.crack; };
    if (response && (std::any_of(boundaries.conductivity.begin(),
                                 boundaries.conductivity.end(), Cracked) ||
                     std::any_of(boundaries.rational_impedance.begin(),
                                 boundaries.rational_impedance.end(), Cracked)))
    {
      config::RequireDeveloperOption(
          *response,
          "with \"Crack\": true on a Conductivity or RationalImpedance boundary");
    }
  }
  MFEM_VERIFY(!solver.surface_response_correction ||
                  problem.type != ProblemType::BOUNDARYMODE ||
                  solver.surface_response_correction->correction_mode !=
                      config::ElectrostaticSolverData::ResponseCorrectionData::
                          CorrectionMode::SELF_CONSISTENT,
              "Boundary mode does not support SurfaceResponseCorrection CorrectionMode "
              "\"SelfConsistent\"; use \"PostprocessOnly\" or \"Both\"!");
  MFEM_VERIFY(!solver.surface_response_correction ||
                  problem.type != ProblemType::BOUNDARYMODE ||
                  !solver.surface_response_correction->patch_energy,
              "Boundary mode does not support SurfaceResponseCorrection \"PatchEnergy\" "
              "(the per-patch export is a driven / eigenmode option)!");
  // OI-MAXWELL-TRANSLATIONAL-MODE-INERT (decision 1237; fix round P2, decision 1260): the
  // Maxwell path never reads TranslationalDomainCorrection (its domain correction is always
  // the fixed-trace form), so a non-default value would be silently inert; it is refused
  // here, by name, instead (no Maxwell configuration of record sets the key).
  MFEM_VERIFY(
      !solver.surface_response_correction ||
          solver.surface_response_correction->translational_domain_correction ==
              config::ElectrostaticSolverData::ResponseCorrectionData::
                  TranslationalDomainCorrection::FIXED_TRACE,
      "Maxwell \"SurfaceResponseCorrection\" supports \"TranslationalDomainCorrection\" "
      "\"FixedTrace\" only (the driven / eigenmode / boundary mode domain correction is "
      "always fixed-trace; OI-MAXWELL-TRANSLATIONAL-MODE-INERT)!");

  // Mesh cracking of interior boundaries is no longer required for error estimation, and is
  // selected per boundary with the "Crack" option of impedance, rational impedance, and
  // conductivity boundaries.
  if (model.crack_bdr_elements.has_value())
  {
    Mpi::Warning(
        "config[\"Model\"][\"CrackInternalBoundaryElements\"] is deprecated and "
        "will be removed in a future release! By default, the mesh is only cracked "
        "along interior boundaries with PMC or absorbing boundary conditions, and "
        "along impedance, rational impedance, and conductivity boundaries with "
        "\"Crack\": true.\n");
    // The global option overrides the per-boundary choice. The legacy behavior also cracks
    // impedance, rational impedance, and conductivity boundaries with the default "Crack":
    // false, while disabling mesh cracking contradicts the boundaries which request it.
    if (*model.crack_bdr_elements)
    {
      auto NotCracked = [](const auto &data) { return !data.crack; };
      if (std::any_of(boundaries.conductivity.begin(), boundaries.conductivity.end(),
                      NotCracked) ||
          std::any_of(boundaries.impedance.begin(), boundaries.impedance.end(),
                      NotCracked) ||
          std::any_of(boundaries.rational_impedance.begin(),
                      boundaries.rational_impedance.end(), NotCracked))
      {
        Mpi::Warning(
            "config[\"Model\"][\"CrackInternalBoundaryElements\"] = true overrides "
            "\"Crack\": false of impedance, rational impedance, and conductivity "
            "boundaries, which are then modeled as two independent surfaces (cracked)!\n");
      }
    }
    else
    {
      std::set<int> crack_attrs;
      auto Append = [&crack_attrs](const auto &boundary_data)
      {
        for (const auto &data : boundary_data)
        {
          if (data.crack)
          {
            crack_attrs.insert(data.attributes.begin(), data.attributes.end());
          }
        }
      };
      Append(boundaries.conductivity);
      Append(boundaries.impedance);
      Append(boundaries.rational_impedance);
      MFEM_VERIFY(crack_attrs.empty(),
                  "\"Crack\": true on the boundaries with attributes "
                      << fmt::format("{}", fmt::join(crack_attrs, ", "))
                      << " conflicts with "
                         "config[\"Model\"][\"CrackInternalBoundaryElements\"] = false, "
                         "which disables mesh cracking! Remove the deprecated option to "
                         "crack these boundaries, or set \"Crack\": false.");
    }
  }

  // A surface-response library run (a coupon response-matrix build or a library
  // correction) states its crack policy: an unset key selects the default above (interior
  // PEC, Ground, Terminal, and PrescribedPotential sheets are not cracked), which is
  // reported here instead of applied silently.
  if (!model.crack_bdr_elements.has_value() &&
      (solver.electrostatic.response_matrix || solver.electrostatic.response_correction ||
       solver.surface_response_correction))
  {
    Mpi::Warning(
        "config[\"Model\"][\"CrackInternalBoundaryElements\"] is not set in a surface "
        "response library run: the default applies, and interior PEC, Ground, Terminal, "
        "and PrescribedPotential sheets are not cracked! Set the option explicitly (true "
        "selects the legacy cracked mesh; a library correction refuses it on perfect "
        "conductors without \"Developer\": true).\n");
  }

  // Mixed current/flux inductance extraction has one complete-matrix contract: every
  // parallel current element supplies its oriented aperture, and every current port remains
  // open during the flux excitations. Reject partial or silently overridden configurations
  // before any operator is constructed.
  const bool mixed_magnetostatic = problem.type == ProblemType::MAGNETOSTATIC &&
                                   !boundaries.current.empty() &&
                                   !boundaries.fluxloop.empty();
  const InactivePortMode global_inactive_mode = solver.magnetostatic.inactive_port_mode;
  for (const auto &[idx, data] : boundaries.current)
  {
    for (std::size_t e = 0; e < data.elements.size(); e++)
    {
      if (mixed_magnetostatic)
      {
        MFEM_VERIFY(data.elements[e].aperture.has_value(),
                    "Mixed SurfaceCurrent/FluxLoop magnetostatic extraction requires an "
                    "\"Aperture\" for element "
                        << e << " of SurfaceCurrent index " << idx << "!");
      }
      else
      {
        MFEM_VERIFY(!data.elements[e].aperture.has_value(),
                    "SurfaceCurrent \"Aperture\" is only valid for a magnetostatic "
                    "simulation combining SurfaceCurrent and FluxLoop excitations!");
      }
    }
    if (mixed_magnetostatic)
    {
      const auto inactive_mode = data.inactive_port_mode.value_or(global_inactive_mode);
      MFEM_VERIFY(inactive_mode == InactivePortMode::OPEN,
                  "Mixed SurfaceCurrent/FluxLoop magnetostatic extraction requires "
                  "SurfaceCurrent index "
                      << idx << " to use \"InactiveMode\": \"Open\"!");
    }
  }

  const bool has_frequency_dependent_permittivity = std::any_of(
      domains.materials.begin(), domains.materials.end(),
      [](const auto &material) { return material.HasFrequencyDependentPermittivity(); });
  if (has_frequency_dependent_permittivity)
  {
    // Static problems use the zero-frequency limit (MaterialOperator). Transient problems
    // would need the time-domain response of a model defined in frequency.
    MFEM_VERIFY(problem.type != ProblemType::TRANSIENT,
                "Frequency-dependent material Permittivity is not supported for Transient "
                "simulations!");
    WarnPermittivityModelDefects();
  }

  // The tables of the conductor terms of the materials and of the conductivity boundaries
  // contain the frequencies of the simulation: the samples, the frequency of a boundary
  // mode, or the target range of an eigenmode simulation.
  std::vector<std::pair<double, std::string>> freqs;  // GHz, and its description
  if (problem.type == ProblemType::DRIVEN)
  {
    for (double f : solver.driven.sample_f)
    {
      freqs.emplace_back(f, fmt::format("The frequency sample {:.6g} GHz", f));
    }
  }
  else if (problem.type == ProblemType::BOUNDARYMODE)
  {
    const double f = solver.boundary_mode.freq;
    freqs.emplace_back(f, fmt::format("Freq = {:.6g} GHz", f));
  }
  else if (problem.type == ProblemType::EIGENMODE)
  {
    const double f = solver.eigenmode.target, f_upper = solver.eigenmode.target_upper;
    freqs.emplace_back(f, fmt::format("Target = {:.6g} GHz", f));
    freqs.emplace_back(f_upper,
                       fmt::format("TargetUpper = {:.6g} GHz{}", f_upper,
                                   (f_upper == 3 * f) ? " (3 × Target by default)" : ""));
  }
  const auto conductor_terms = permittivity::ConductorTerms(domains, boundaries);
  for (const auto &[f, name] : freqs)
  {
    MFEM_VERIFY(permittivity::GetConductorTermAccuracy(
                    conductor_terms, 2.0 * std::numbers::pi * 1.0e9 * f) !=
                    permittivity::ConductorTermAccuracy::OUTSIDE_TABLE,
                name << " lies outside a TabulatedConductivity permittivity term!");
  }

  // The anchor solves are part of adaptive driven circuit synthesis.
  if (problem.type != ProblemType::DRIVEN || !solver.driven.adaptive_circuit_synthesis)
  {
    for (const auto &[idx, data] : boundaries.lumpedport)
    {
      if (data.synthesis_anchor)
      {
        Mpi::Warning("\"SynthesisAnchor\" of lumped port {:d} has no effect without "
                     "adaptive driven circuit synthesis (\"AdaptiveCircuitSynthesis\")!\n",
                     idx);
      }
    }
  }
  else
  {
    // The quasistatic anchor solves need the static limit of the model, which the stretch
    // of a PML region does not have.
    if (!domains.pml.empty())
    {
      for (const auto &[idx, data] : boundaries.lumpedport)
      {
        MFEM_VERIFY(!data.synthesis_anchor,
                    fmt::format("\"SynthesisAnchor\" of lumped port {:d} is not supported "
                                "with PML regions!",
                                idx));
      }
    }

    // The anchor modes go to the raw reduced model only (#1157): a self-consistent
    // correction would build its corrected reduced model without them (the path is parked).
    if (solver.surface_response_correction &&
        solver.surface_response_correction->IncludesSelfConsistent())
    {
      for (const auto &[idx, data] : boundaries.lumpedport)
      {
        MFEM_VERIFY(!data.synthesis_anchor,
                    fmt::format("\"SynthesisAnchor\" of lumped port {:d} is not supported "
                                "with a self-consistent \"SurfaceResponseCorrection\" "
                                "(\"CorrectionMode\": \"SelfConsistent\" or \"Both\"): "
                                "the anchor modes reach the raw reduced model only; use "
                                "\"PostprocessOnly\" or remove \"SynthesisAnchor\"!",
                                idx));
      }
    }

    // The samples of an excitation index span the quasistatic response to the combined
    // drive of its ports, and an anchor that of its port, so that the basis has the
    // quasistatic responses of the k ports with an inductance under an excitation index
    // when k - 1 of them have an anchor, and that of a port with an inductance which is not
    // excited only when it has one.
    std::map<int, std::vector<int>> unanchored;  // By excitation index, 0 when not excited
    for (const auto &[idx, data] : boundaries.lumpedport)
    {
      if (data.active && data.include_in_synthesis && (data.L != 0.0 || data.Ls != 0.0) &&
          !data.synthesis_anchor)
      {
        unanchored[data.excitation].push_back(idx);
      }
    }
    for (const auto &[excitation, ports] : unanchored)
    {
      const bool plural = (ports.size() > 1);
      if (excitation == 0)
      {
        Mpi::Warning("Lumped port{} {} {} an inductance and {} not excited, but no "
                     "\"SynthesisAnchor\": the synthesized circuit may underestimate the "
                     "static inductance across {}!\n",
                     plural ? "s" : "", fmt::join(ports, ", "), plural ? "have" : "has",
                     plural ? "are" : "is", plural ? "them" : "it");
      }
      else if (plural)
      {
        Mpi::Warning("Lumped ports {} have an inductance and share excitation index {:d}, "
                     "but no \"SynthesisAnchor\", which all but one of them need: the "
                     "synthesized circuit may underestimate the static inductance across "
                     "them!\n",
                     fmt::join(ports, ", "), excitation);
      }
    }
  }

  // A far-field surface on a periodic boundary cuts through the periodic structure instead
  // of enclosing it or crossing the cell over it, so its integral is not a far field.
  {
    const auto periodic = boundaries.GetPeriodicAttributes();
    for (auto attr : boundaries.postpro.farfield.attributes)
    {
      MFEM_VERIFY(!std::ranges::binary_search(periodic, attr),
                  "FarField attribute "
                      << attr
                      << " is a periodic boundary (a donor or receiver "
                         "attribute of Boundaries.Periodic): the far-field "
                         "surface must not lie on a periodic boundary!");
    }
  }

  // Check that the provided domain and boundary objects are all supported by the requested
  // problem type.
  if (problem.type == ProblemType::DRIVEN)
  {
    // Surface current and current dipole sources are part of every excitation, so that
    // they radiate in the scattered field of a plane wave.
    if (!domains.plane_wave.empty() &&
        (!boundaries.current.empty() || !domains.current_dipole.empty()))
    {
      Mpi::Warning(
          "Surface current and current dipole sources are added to every "
          "excitation, also to those with a plane wave: their radiation is part of "
          "the scattered field, its far field and the radar cross section!\n");
    }
    for (const auto &[idx, data] : domains.plane_wave)
    {
      // Not the structured binding: Clang cannot capture one in a lambda with OpenMP.
      const int excitation = data.excitation;
      std::vector<int> ports;
      auto Add = [&](const auto &port_map)
      {
        for (const auto &[port_idx, port] : port_map)
        {
          if (port.excitation == excitation)
          {
            ports.push_back(port_idx);
          }
        }
      };
      Add(boundaries.lumpedport);
      Add(boundaries.waveport);
      Add(boundaries.floquetport);
      if (!ports.empty())
      {
        std::ranges::sort(ports);
        const bool plural = (ports.size() > 1);
        Mpi::Warning("Port{} {} {} excited with plane wave {:d} (excitation {:d}): {} "
                     "radiation is part of the scattered field, its far field and the "
                     "radar cross section!\n",
                     plural ? "s" : "", fmt::join(ports, ", "), plural ? "are" : "is", idx,
                     excitation, plural ? "their" : "its");
      }
    }
    // Driven (frequency) solver itself has no unsupported domain or boundary objects.
    // Can't synthesize non-LRC circuit (same conditions as eigenmode solver)
    MFEM_VERIFY(!solver.driven.adaptive_circuit_synthesis ||
                    solver.driven.adaptive_tol > 0.0,
                "Driven system with circuit synthesis (AdaptiveCircuitSynthesis) requires "
                "adaptive frequency sweep (AdaptiveTol > 0.0)!\n");
    // DrivenSolver reverts an adaptive sweep with too few samples to a uniform sweep, but
    // circuit synthesis has no such fallback: PROM initialization and the error indicator
    // need two distinct samples (sample_f is deduplicated when parsed).
    MFEM_VERIFY(!solver.driven.adaptive_circuit_synthesis ||
                    solver.driven.sample_f.size() >= 2,
                "Driven system with circuit synthesis (AdaptiveCircuitSynthesis) requires "
                "at least two distinct frequency samples!\n");
    // A plane wave is not a port of the synthesized circuit, and its excitation is not
    // linear in the frequency.
    MFEM_VERIFY(!solver.driven.adaptive_circuit_synthesis || domains.plane_wave.empty(),
                "Driven system with circuit synthesis (AdaptiveCircuitSynthesis) does not "
                "support plane wave excitations (PlaneWave)!\n");
    MFEM_VERIFY(!solver.driven.adaptive_circuit_synthesis ||
                    !boundaries.lumpedport.empty() || !boundaries.waveport.empty(),
                "Driven system with circuit synthesis (AdaptiveCircuitSynthesis) requires "
                "at least one port (LumpedPort or WavePort) boundary condition!\n");
    MFEM_VERIFY(!solver.driven.adaptive_circuit_synthesis || boundaries.floquetport.empty(),
                "Driven system with circuit synthesis (AdaptiveCircuitSynthesis) does not "
                "yet support Floquet port boundaries. The Floquet Robin dispersion is "
                "handled in the online PROM sweep but has not been folded into the "
                "synthesised circuit pencil.\n");
    // The Floquet terms of a wave vector k make the system matrices Hermitian rather than
    // complex symmetric (the transpose of the problem for k is the one for -k), so that the
    // synthesized inverse inductance, inverse resistance, and capacitance matrices would
    // not be symmetric. The wave vector is nonzero as for MaterialOperator::HasWaveVector.
    const auto &k = boundaries.periodic.wave_vector;
    MFEM_VERIFY(!solver.driven.adaptive_circuit_synthesis ||
                    std::hypot(k[0], k[1], k[2]) <= std::numeric_limits<double>::epsilon(),
                "Driven system with circuit synthesis (AdaptiveCircuitSynthesis) does not "
                "support a nonzero Floquet wave vector (FloquetWaveVector): its terms make "
                "the system matrices Hermitian rather than complex symmetric, so the "
                "synthesized circuit matrices would not be symmetric.\n");
    // With a Floquet wave vector, B has a k × E term besides the curl of E, which the
    // written curl of the basis does not contain.
    MFEM_VERIFY(
        !solver.driven.adaptive_save_basis ||
            std::hypot(k[0], k[1], k[2]) <= std::numeric_limits<double>::epsilon(),
        "Driven system with the basis output (AdaptiveSaveBasis) does not support a "
        "nonzero Floquet wave vector (FloquetWaveVector): the magnetic flux density "
        "then has a k × E term which the written curl of the basis does not "
        "contain.\n");
    // Second-order absorbing (farfield), surface-conductivity, and rational surface
    // impedance boundaries are supported in circuit synthesis: their frequency-dependent
    // contributions are folded into the synthesised pencil via the same auxiliary-state
    // path as the wave ports (the 2nd-order ABC's 0.5/ω as an exact pole at ω=0, with the
    // sign of β inside the boundary matrix; surface
    // conductivity's iω/Z(ω) and the rational impedance's Robin coefficient s·D(s)/N(s)
    // by a polynomial + AAA fit). See RomOperator::CalculateNormalizedPROMMatrices.
    // Wave ports are supported via an automatic polynomial fit of the modal dispersion,
    // augmented with AAA residual poles when the polynomial residual exceeds AdaptiveTol.
    // The runtime check is in RomOperator::CalculateNormalizedPROMMatrices.
    // WavePortPEC (boundaries.auxpec) is also supported: it only affects the per-port
    // cross-section eigenvalue problem (forces the port submesh outer rim to PEC) and
    // does not change the parent FE system, so synthesis works correctly with it.
  }
  else if (problem.type == ProblemType::EIGENMODE)
  {
    // No unsupported domain or boundary objects for frequency domain driven simulations.
  }
  else if (problem.type == ProblemType::ELECTROSTATIC)
  {
    if (!boundaries.farfield.empty())
    {
      Mpi::Warning(
          "Electrostatic problem type does not support absorbing boundary conditions!\n");
    }
    if (!boundaries.conductivity.empty())
    {
      Mpi::Warning("Electrostatic problem type does not support surface conductivity "
                   "boundary conditions!\n");
    }
    if (!boundaries.impedance.empty())
    {
      Mpi::Warning("Electrostatic problem type does not support surface impedance boundary "
                   "conditions!\n");
    }
    if (!boundaries.rational_impedance.empty())
    {
      Mpi::Warning("Electrostatic problem type does not support rational surface "
                   "impedance boundary conditions!\n");
    }
    if (!boundaries.auxpec.empty() || !boundaries.waveport.empty())
    {
      Mpi::Warning(
          "Electrostatic problem type does not support wave port boundary conditions!\n");
    }
    if (!boundaries.current.empty())
    {
      Mpi::Warning(
          "Electrostatic problem type does not support surface current excitation!\n");
    }
  }
  else if (problem.type == ProblemType::MAGNETOSTATIC)
  {
    if (!boundaries.farfield.empty())
    {
      Mpi::Warning(
          "Magnetostatic problem type does not support absorbing boundary conditions!\n");
    }
    if (!boundaries.conductivity.empty())
    {
      Mpi::Warning("Magnetostatic problem type does not support surface conductivity "
                   "boundary conditions!\n");
    }
    if (!boundaries.impedance.empty())
    {
      Mpi::Warning("Magnetostatic problem type does not support surface impedance boundary "
                   "conditions!\n");
    }
    if (!boundaries.rational_impedance.empty())
    {
      Mpi::Warning("Magnetostatic problem type does not support rational surface "
                   "impedance boundary conditions!\n");
    }
    if (!boundaries.lumpedport.empty())
    {
      Mpi::Warning(
          "Magnetostatic problem type does not support lumped port boundary conditions!\n");
    }
    if (!boundaries.auxpec.empty() || !boundaries.waveport.empty())
    {
      Mpi::Warning(
          "Magnetostatic problem type does not support wave port boundary conditions!\n");
    }
    if (!boundaries.postpro.dielectric.empty())
    {
      Mpi::Warning("Magnetostatic problem type does not support boundary interface "
                   "dielectric loss postprocessing!\n");
    }
  }
  else if (problem.type == ProblemType::TRANSIENT)
  {
    if (!boundaries.conductivity.empty())
    {
      Mpi::Warning("Transient problem type does not support surface conductivity boundary "
                   "conditions!\n");
    }
    if (!boundaries.rational_impedance.empty())
    {
      Mpi::Warning("Transient problem type does not support rational surface "
                   "impedance boundary conditions!\n");
    }
    if (!boundaries.auxpec.empty() || !boundaries.waveport.empty())
    {
      Mpi::Warning(
          "Transient problem type does not support wave port boundary conditions!\n");
    }
    for (const auto &[idx, data] : boundaries.lumpedport)
    {
      // The excitation weight is frequency independent, so it can only be represented in
      // the time domain when it is real, that is, when the phase is a multiple of 180
      // degrees.
      MFEM_VERIFY(
          ExcitationWeight(data.excitation_amplitude, data.excitation_phase).imag() == 0.0,
          fmt::format("Transient simulations require a real excitation: "
                      "\"ExcitationPhase\" must be a multiple of 180 degrees on lumped "
                      "port index {:d}",
                      idx));
    }
    if (!boundaries.farfield.empty() && boundaries.farfield.order > 1)
    {
      Mpi::Warning("Transient problem type does not support absorbing boundary conditions "
                   "with order > 1!\n");
    }
  }
  else if (problem.type == ProblemType::BOUNDARYMODE)
  {
    MFEM_VERIFY(solver.boundary_mode.n >= 1,
                "BoundaryMode solver requires at least one mode (n >= 1)!");
    if (!boundaries.lumpedport.empty())
    {
      Mpi::Warning("BoundaryMode problem type does not support lumped port boundary "
                   "conditions!\n");
    }
    if (!boundaries.current.empty())
    {
      Mpi::Warning(
          "BoundaryMode problem type does not support surface current excitation!\n");
    }
  }

  // Plane waves are excitations of driven simulations (the eigenmode and transient solvers
  // reject them when setting up the operators), which the other problem types ignore.
  if (!domains.plane_wave.empty() && (problem.type == ProblemType::ELECTROSTATIC ||
                                      problem.type == ProblemType::MAGNETOSTATIC ||
                                      problem.type == ProblemType::BOUNDARYMODE))
  {
    Mpi::Warning("{} problem type does not support plane wave excitations "
                 "(\"PlaneWave\")!\n",
                 problem.type == ProblemType::ELECTROSTATIC
                     ? "Electrostatic"
                     : (problem.type == ProblemType::MAGNETOSTATIC ? "Magnetostatic"
                                                                   : "BoundaryMode"));
  }

  // Superconductor sheet boundaries (kinetic inductance) are only meaningful for the
  // magnetostatic total-inductance extraction.
  if (!boundaries.superconductor.empty() && problem.type != ProblemType::MAGNETOSTATIC)
  {
    Mpi::Warning(
        "Only the Magnetostatic problem type supports Superconductor sheet boundary "
        "conditions!\n");
  }

  // A two-sided superconductor film is modeled on a solution space broken across its faces,
  // which must stay interior faces: the deprecated global option would crack the mesh along
  // the film.
  MFEM_VERIFY(
      !model.crack_bdr_elements.value_or(false) ||
          std::none_of(boundaries.superconductor.begin(), boundaries.superconductor.end(),
                       [](const auto &data) { return data.two_sided; }),
      "Superconductor boundary \"TwoSided\" cannot be used with "
      "\"CrackInternalBoundaryElements\": true, which cracks the mesh along the film!");

  // A PML region only absorbs in frequency domain simulations. In a transient simulation
  // it would be a regular material, terminated by the outer boundary of the layer, which
  // reflects (static simulations treat PML regions as regular materials, see
  // MaterialOperator).
  MFEM_VERIFY(problem.type != ProblemType::TRANSIENT ||
                  std::ranges::all_of(domains.pml,
                                      [](const auto &pml) { return pml.IsExtruded(); }),
              "config[\"Domains\"][\"PML\"] is not supported for transient simulations!");

  // The extruded PML of config["Boundaries"]["PML"] is built on the serial mesh, of prisms
  // and hexahedra, which only nonconformal adaptive refinement refines. Its boundary
  // becomes an interior boundary, between the physical region and the layer.
  std::vector<int> extruded_attributes;
  for (const auto &pml : domains.pml)
  {
    extruded_attributes.insert(extruded_attributes.end(), pml.extrusion.attributes.begin(),
                               pml.extrusion.attributes.end());
  }
  std::ranges::sort(extruded_attributes);
  const auto dup = std::ranges::adjacent_find(extruded_attributes);
  MFEM_VERIFY(dup == extruded_attributes.end(),
              "Boundary attribute " << ((dup != extruded_attributes.end()) ? *dup : 0)
                                    << " is in more than one entry of "
                                       "config[\"Boundaries\"][\"PML\"]!");
  for (const auto &pml : domains.pml)
  {
    if (!pml.IsExtruded())
    {
      continue;
    }
    MFEM_VERIFY(problem.type == ProblemType::DRIVEN ||
                    problem.type == ProblemType::EIGENMODE,
                "config[\"Boundaries\"][\"PML\"] is only available for driven and "
                "eigenmode simulations!");
    MFEM_VERIFY(model.refinement.max_it == 0 || model.refinement.nonconformal,
                "config[\"Boundaries\"][\"PML\"] extrudes prisms and hexahedra, which "
                "require nonconformal adaptive mesh refinement!");
    for (auto attr : pml.extrusion.attributes)
    {
      MFEM_VERIFY(!std::ranges::binary_search(boundaries.attributes, attr),
                  "Boundary attribute "
                      << attr
                      << " of config[\"Boundaries\"][\"PML\"] cannot have "
                         "another boundary condition!");
    }
  }

  for (auto &pml : domains.pml)
  {
    if (pml.frequency_dependent || pml.reference_frequency > 0.0)
    {
      continue;
    }
    MFEM_VERIFY(pml.reference_frequency < 0.0,
                "\"PML.ReferenceFrequency\" must be positive when specified. Omit it "
                "to use the solver default.");

    double reference_frequency = -1.0;
    if (problem.type == ProblemType::DRIVEN)
    {
      MFEM_VERIFY(!solver.driven.sample_f.empty(),
                  "Static PML default ReferenceFrequency requires at least one driven "
                  "sample frequency!");
      // The absorption of a static PML grows with frequency: use the lowest frequency so
      // that the reflection target is met at all frequencies.
      reference_frequency = *std::ranges::min_element(solver.driven.sample_f);
    }
    else if (problem.type == ProblemType::EIGENMODE)
    {
      reference_frequency = solver.eigenmode.target;
    }
    if (problem.type == ProblemType::DRIVEN || problem.type == ProblemType::EIGENMODE)
    {
      // PML regions are only supported for driven and eigenmode simulations, and treated
      // as regular materials otherwise (see MaterialOperator).
      MFEM_VERIFY(reference_frequency > 0.0,
                  "Static PML requires a positive reference frequency. Set "
                  "\"PML.ReferenceFrequency\", use positive driven sample frequencies, "
                  "or set a positive Eigenmode target.");
      pml.reference_frequency = reference_frequency;
    }
  }

  // Resolve default values in configuration file.
  if (solver.linear.type == LinearSolver::DEFAULT)
  {
    if (problem.type == ProblemType::ELECTROSTATIC)
    {
      solver.linear.type = LinearSolver::BOOMER_AMG;
    }
    else if (problem.type == ProblemType::MAGNETOSTATIC ||
             problem.type == ProblemType::TRANSIENT)
    {
      solver.linear.type = LinearSolver::AMS;
    }
    else
    {
      // Prefer sparse direct solver for frequency domain problems if available.
#if defined(MFEM_USE_STRUMPACK)
      solver.linear.type = LinearSolver::STRUMPACK;
#elif defined(MFEM_USE_SUPERLU)
      solver.linear.type = LinearSolver::SUPERLU;
#elif defined(MFEM_USE_MUMPS)
      solver.linear.type = LinearSolver::MUMPS;
#else
      solver.linear.type = LinearSolver::AMS;
#endif
    }
  }
  if ((solver.linear.type == LinearSolver::STRUMPACK ||
       solver.linear.type == LinearSolver::STRUMPACK_MP) &&
      problem.type == ProblemType::MAGNETOSTATIC)
  {
    Mpi::Warning("STRUMPACK does not support the singular curl-curl operator in "
                 "magnetostatic problems, use AMS or another iterative solver instead!\n");
  }
  if (solver.linear.krylov_solver == KrylovSolver::DEFAULT)
  {
    // Problems with SPD operators use CG by default, else GMRES.
    if (problem.type == ProblemType::ELECTROSTATIC ||
        problem.type == ProblemType::MAGNETOSTATIC ||
        problem.type == ProblemType::TRANSIENT)
    {
      solver.linear.krylov_solver = KrylovSolver::CG;
    }
    else
    {
      solver.linear.krylov_solver = KrylovSolver::GMRES;
    }
  }
  if (solver.linear.max_size < 0)
  {
    solver.linear.max_size = solver.linear.max_it;
  }
  if (solver.linear.initial_guess < 0)
  {
    if (problem.type == ProblemType::DRIVEN || problem.type == ProblemType::TRANSIENT ||
        problem.type == ProblemType::ELECTROSTATIC ||
        problem.type == ProblemType::MAGNETOSTATIC)
    {
      // Default true for driven (adaptive frequency sweeps certify convergence from the
      // PROM solution), transient, electrostatic, and magnetostatic simulations.
      solver.linear.initial_guess = 1;
    }
    else
    {
      solver.linear.initial_guess = 0;
    }
  }
  if (solver.linear.mg_max_levels < 0)
  {
    if (problem.type == ProblemType::BOUNDARYMODE)
    {
      // Default off for 2D boundary mode analysis (user can enable with MGMaxLevels > 1).
      solver.linear.mg_max_levels = 1;
    }
    else
    {
      solver.linear.mg_max_levels = 100;
    }
  }
  if (solver.linear.complex_coarse_solve &&
      (problem.type == ProblemType::DRIVEN || problem.type == ProblemType::EIGENMODE ||
       problem.type == ProblemType::BOUNDARYMODE) &&
      (solver.linear.type == LinearSolver::AMS ||
       solver.linear.type == LinearSolver::BOOMER_AMG) &&
      !(problem.type == ProblemType::BOUNDARYMODE && solver.linear.mg_max_levels == 1))
  {
    // AMS and BoomerAMG are built for the real-valued matrix of the finite element space.
    // With the equivalent real-valued system of twice the size of the complex-valued
    // matrix, AMS aborts and BoomerAMG is not a preconditioner with which the solves
    // converge, so they keep the real-valued approximation. A boundary mode problem
    // without multigrid replaces them by a sparse direct solver, which supports the
    // option, as the mode solver of wave ports does: the wave ports without their own
    // "ComplexCoarseSolve" keep the inherited value (unless "PCMatReal" overrides it).
    if (!solver.linear.pc_mat_real)
    {
      for (auto &[idx, port] : boundaries.waveport)
      {
        if (!port.complex_coarse_solve)
        {
          port.complex_coarse_solve = true;
        }
      }
    }
    Mpi::Warning("\"ComplexCoarseSolve\" is not supported with the {} linear solver and "
                 "is disabled!\n",
                 ToString(solver.linear.type));
    solver.linear.complex_coarse_solve = false;
  }
  if (solver.linear.pc_mat_shifted < 0)
  {
    if (problem.type == ProblemType::DRIVEN && solver.linear.type == LinearSolver::AMS)
    {
      // Default true for driven simulations using AMS.
      solver.linear.pc_mat_shifted = 1;
    }
    else if (problem.type == ProblemType::BOUNDARYMODE && solver.linear.mg_max_levels > 1)
    {
      // Default true for 2D boundary mode with multigrid (shift-and-invert near-zero mass).
      solver.linear.pc_mat_shifted = 1;
    }
    else
    {
      solver.linear.pc_mat_shifted = 0;
    }
  }
  // Selective inversion in the STRUMPACK coarse solvers (not a configuration key). The
  // inverses add to the time of each factorization and save time in each solve with it,
  // which pays when a factorization serves many solves: the modes, time steps, terminals
  // or sources of the other problem types, against the few tens of solves of one frequency
  // and excitation of a driven problem.
  solver.linear.strumpack_selective_inversion = (problem.type != ProblemType::DRIVEN);
  // The Cholesky fronts of STRUMPACK (not a configuration key; linalg/strumpack.hpp), for
  // the symmetric positive definite matrices of electrostatic and transient problems, when
  // the fronts are not compressed. Not for the curl-curl matrix of a magnetostatic problem,
  // which is only semi-definite outside the London domains, nor for the shifted
  // preconditioner matrix of an eigenmode or driven problem, the coarse solve of its
  // multigrid, where they gain nothing.
#if defined(MFEM_USE_STRUMPACK)
  solver.linear.strumpack_cholesky =
      (problem.type == ProblemType::ELECTROSTATIC ||
       problem.type == ProblemType::TRANSIENT) &&
      solver.linear.strumpack_compression_type == SparseCompression::NONE &&
      StrumpackHasCholeskyFronts();
#endif
  // The block solve of the electrostatic sources (drivers/electrostaticblocksolve.hpp)
  // applies one exact factorization to several right-hand sides at once and hands each
  // source's block solution to that source's Krylov solve as its initial guess.
  if (problem.type == ProblemType::ELECTROSTATIC &&
      solver.electrostatic.block_solve_size > 0)
  {
    const auto &linear = solver.linear;
    MFEM_VERIFY(linear.type == LinearSolver::STRUMPACK ||
                    linear.type == LinearSolver::MUMPS,
                "Electrostatic \"BlockSolveSize\" requires the linear solver \"Type\" "
                "STRUMPACK or MUMPS (a block is solved by one exact factorization; MFEM's "
                "SuperLU solver keeps the number of right-hand sides of its first solve)!");
    MFEM_VERIFY(linear.mg_max_levels == 1,
                "Electrostatic \"BlockSolveSize\" requires \"MGMaxLevels\": 1 (a multigrid "
                "preconditioner is not one factorization)!");
    MFEM_VERIFY(
        linear.krylov_solver == KrylovSolver::FGMRES ||
            (linear.krylov_solver == KrylovSolver::GMRES &&
             linear.pc_side == PreconditionerSide::RIGHT),
        "Electrostatic \"BlockSolveSize\" requires \"KSPType\" FGMRES, or GMRES with "
        "\"PCSide\" Right (the other Krylov solvers apply the factorization again "
        "to the initial guess)!");
    using ArchiveMode = config::ElectrostaticSolverData::ResponseArchiveData::Mode;
    const auto &archive = solver.electrostatic.response_archive;
    MFEM_VERIFY(
        linear.initial_guess == 1,
        "Electrostatic \"BlockSolveSize\" requires \"InitialGuess\" true (the block "
        "solution is each source's initial guess)!");
    MFEM_VERIFY(!archive || !archive->mode || *archive->mode == ArchiveMode::NONE,
                "Electrostatic \"BlockSolveSize\" is not supported with a "
                "\"ResponseArchive\" mode!");
    MFEM_VERIFY(!solver.electrostatic.response_correction,
                "Electrostatic \"BlockSolveSize\" is not supported with a "
                "\"ResponseCorrection\"!");
  }
  // Magnetostatic superconducting domains, with a London depth.
  const bool london_domains =
      problem.type == ProblemType::MAGNETOSTATIC &&
      std::any_of(domains.materials.begin(), domains.materials.end(),
                  [](const auto &data) { return std::abs(data.lambda_L) > 0.0; });
  // The preconditioner matrix symmetry for sparse direct solvers is a derived runtime
  // property; it is computed at Ksp construction (see GetPreconditionerMatrixSymmetry)
  // rather than stored on LinearSolverData.
  if (solver.linear.mg_smooth_aux < 0)
  {
    // A London sheet's or domain's shifted preconditioner lifts the gradients off the
    // curl-curl kernel, so they need the distributive relaxation that the pure curl-curl
    // problem does not.
    const bool london_pc = problem.type == ProblemType::MAGNETOSTATIC &&
                           solver.linear.london_pc_shift > 0.0 &&
                           (!boundaries.superconductor.empty() ||
                            !boundaries.fluxloop.empty() || london_domains);
    if (london_pc)
    {
      solver.linear.mg_smooth_aux = 1;
    }
    else if (problem.type == ProblemType::ELECTROSTATIC ||
             problem.type == ProblemType::MAGNETOSTATIC)
    {
      // Disable auxiliary space smoothing using distributive relaxation by default for
      // problems which don't need it.
      solver.linear.mg_smooth_aux = 0;
    }
    else
    {
      solver.linear.mg_smooth_aux = 1;
    }
  }
  // The magnetostatic auxiliary operators come with the gauge shift (see
  // CurlCurlOperator::GetPreconditionerMatrix).
  MFEM_VERIFY(problem.type != ProblemType::MAGNETOSTATIC ||
                  solver.linear.mg_smooth_aux <= 0 || solver.linear.london_pc_shift > 0.0,
              "Magnetostatic simulations with \"MGAuxiliarySmoother\" require a positive "
              "\"LondonPCShift\"!");
  // One-sided V-cycles make a nonsymmetric preconditioner, for GMRES and FGMRES only. By
  // default, the first two linear solves of eigenmode problems choose between them and
  // symmetric V-cycles. Other problems keep symmetric V-cycles: one-sided ones can slow
  // down the strongly indefinite systems of driven problems and boundary mode solves.
  const bool gmres = (solver.linear.krylov_solver == KrylovSolver::GMRES ||
                      solver.linear.krylov_solver == KrylovSolver::FGMRES);
  if (solver.linear.mg_cycle == MultigridCycle::DEFAULT)
  {
    solver.linear.mg_cycle = (gmres && problem.type == ProblemType::EIGENMODE)
                                 ? MultigridCycle::AUTO
                                 : MultigridCycle::SYMMETRIC;
  }
  MFEM_VERIFY(solver.linear.mg_cycle == MultigridCycle::SYMMETRIC || gmres,
              "One-sided multigrid V-cycles (\"MGCycleType\") require the GMRES or FGMRES "
              "Krylov solver (\"KSPType\")!");
  if (solver.linear.mg_smooth_order < 0)
  {
    solver.linear.mg_smooth_order = std::max(2 * solver.order, 4);
  }
  // A FilmAttributes boundary not declared a Superconductor is the λ→0 London limit:
  // register it as a sheet with small effective L_ksq = λ⊥ = pec_lperp. The sheet
  // inductance is L_ksq = λ·coth(d/λ); take λ = pec_lperp in its thick-film limit d ≫ λ
  // (coth → 1) so L_ksq = pec_lperp independent of the finite-thickness correction. Must
  // run before the ams_singular_op default below.
  if (problem.type == ProblemType::MAGNETOSTATIC)
  {
    std::set<int> sc_attrs;
    for (const auto &sc : boundaries.superconductor)
    {
      sc_attrs.insert(sc.attributes.begin(), sc.attributes.end());
    }
    for (const auto &[idx, fl] : boundaries.fluxloop)
    {
      for (auto attr : fl.film_attributes)
      {
        if (sc_attrs.insert(attr).second)
        {
          config::SuperconductorData sc;
          sc.lambda_L = fl.pec_lperp;
          sc.thickness = 50.0 * fl.pec_lperp;  // d >> λ: coth(d/λ) → 1, L_ksq → pec_lperp
          sc.attributes = {attr};
          boundaries.superconductor.push_back(sc);
        }
      }
    }
  }
  if (solver.linear.ams_singular_op < 0)
  {
    // A Superconductor sheet's (1/L_ksq) M_sheet penalty, or a London domain's mass, leaves
    // a residual gradient null space, so K̃ is not the pure singular curl-curl operator; use
    // full AMS (G-space corrections) rather than singular-AMS, which stalls in parallel.
    const bool has_london_film = !boundaries.superconductor.empty();
    solver.linear.ams_singular_op =
        (problem.type == ProblemType::MAGNETOSTATIC && !has_london_film && !london_domains);
  }
  if (solver.linear.amg_agg_coarsen < 0)
  {
    solver.linear.amg_agg_coarsen = (problem.type == ProblemType::ELECTROSTATIC ||
                                     problem.type == ProblemType::MAGNETOSTATIC ||
                                     problem.type == ProblemType::TRANSIENT);
  }
  if (solver.linear.ams_max_it < 0)
  {
    solver.linear.ams_max_it = solver.order;
  }
  if (solver.linear.mg_cycle_it < 0)
  {
    if ((problem.type == ProblemType::EIGENMODE || problem.type == ProblemType::DRIVEN) &&
        solver.linear.type == LinearSolver::AMS)
    {
      // For frequency-domain problems with AMS, 2 multigrid cycles usually leads to fewer
      // iterations and comparable or faster runtimes.
      solver.linear.mg_cycle_it = 2;
    }
    else
    {
      solver.linear.mg_cycle_it = 1;
    }
  }
  if (solver.linear.reorder_reuse && solver.linear.drop_small_entries &&
      solver.linear.complex_coarse_solve && (problem.type == ProblemType::EIGENMODE) &&
      (!boundaries.waveport.empty() || !boundaries.conductivity.empty() ||
       (!boundaries.farfield.empty() && boundaries.farfield.order > 1)))
  {
    // Do not reuse the sparsity pattern for nonlinear eigenmode simulations with complex
    // coarse preconditioners when dropping small entries. In those cases, the sparsity
    // pattern of the first preconditioner (purely real coefficients) will be different from
    // subsequent preconditioners with complex coefficients.
    solver.linear.reorder_reuse = false;
  }

  // EigenSolverBackend::DEFAULT and TimeSteppingScheme::DEFAULT are header-level
  // aliases for the concrete values, so default-constructed fields are already at
  // their resolved values and no runtime resolution is needed here.

  // The PML subdomain correction is part of the geometric multigrid preconditioner, and
  // uses a sparse direct solver. By default, it is used for frequency domain problems with
  // PML regions, since the multigrid smoothers do not converge on the PML equations of
  // strongly absorbing layers.
  const bool has_pml =
      (problem.type == ProblemType::DRIVEN || problem.type == ProblemType::EIGENMODE) &&
      !domains.pml.empty();
  if (solver.linear.pml_subdomain_solver == PMLSubdomainSolver::DEFAULT)
  {
#if defined(MFEM_USE_SUPERLU) || defined(MFEM_USE_STRUMPACK) || defined(MFEM_USE_MUMPS)
    constexpr bool has_direct = true;
#else
    const bool has_direct = (solver.linear.type == LinearSolver::CUDSS);
#endif
    solver.linear.pml_subdomain_solver =
        (has_direct && has_pml && solver.linear.mg_max_levels > 1)
            ? PMLSubdomainSolver::DIRECT
            : PMLSubdomainSolver::NONE;
  }

  // AMS relies on a real-valued approximation of the system matrix, which the PML terms of
  // strongly absorbing layers make indefinite: the preconditioner then breaks down, and the
  // Krylov solver can report convergence to a meaningless solution.
  MFEM_VERIFY(!has_pml || solver.linear.type != LinearSolver::AMS,
              "PML regions are not supported with the AMS linear solver! Use a sparse "
              "direct solver (\"Type\": \"SuperLU\", \"STRUMPACK\", \"MUMPS\", or "
              "\"cuDSS\"), which requires building Palace with SuperLU_DIST, STRUMPACK, "
              "MUMPS, or cuDSS.");
  if (solver.linear.pml_subdomain_solver != PMLSubdomainSolver::NONE &&
      solver.linear.mg_max_levels == 1)
  {
    Mpi::Warning("config[\"Solver\"][\"Linear\"][\"PMLSubdomainSolver\"] is only used with "
                 "geometric multigrid preconditioning (\"MGMaxLevels\" > 1)!\n");
  }
#if !defined(MFEM_USE_SUPERLU) && !defined(MFEM_USE_STRUMPACK) && !defined(MFEM_USE_MUMPS)
  MFEM_VERIFY(solver.linear.pml_subdomain_solver != PMLSubdomainSolver::DIRECT ||
                  solver.linear.type == LinearSolver::CUDSS,
              "PML subdomain solver \"Direct\" requested but Palace was not built with a "
              "sparse direct solver (SuperLU_DIST, STRUMPACK, or MUMPS)!");
#endif

  // Validate build-availability of requested solver backends. Centralized here so
  // downstream code never encounters an unavailable backend at runtime.
#if !defined(PALACE_WITH_SLEPC)
  MFEM_VERIFY(solver.eigenmode.type != EigenSolverBackend::SLEPC,
              "Eigenmode solver backend SLEPc requested but Palace was not built with "
              "SLEPc support!");
  for (const auto &[idx, data] : boundaries.waveport)
  {
    MFEM_VERIFY(data.eigen_solver != EigenSolverBackend::SLEPC,
                "Wave port " << idx
                             << " eigen solver SLEPc requested but Palace was not built "
                                "with SLEPc support!");
  }
#endif
#if !defined(PALACE_WITH_ARPACK)
  MFEM_VERIFY(solver.eigenmode.type != EigenSolverBackend::ARPACK,
              "Eigenmode solver backend ARPACK requested but Palace was not built with "
              "ARPACK support!");
  for (const auto &[idx, data] : boundaries.waveport)
  {
    MFEM_VERIFY(data.eigen_solver != EigenSolverBackend::ARPACK,
                "Wave port " << idx
                             << " eigen solver ARPACK requested but Palace was not built "
                                "with ARPACK support!");
  }
#endif
#if !defined(MFEM_USE_SUPERLU)
  MFEM_VERIFY(solver.linear.type != LinearSolver::SUPERLU,
              "Linear solver SuperLU requested but Palace was not built with SuperLU "
              "support!");
#endif
#if !defined(MFEM_USE_STRUMPACK)
  MFEM_VERIFY(solver.linear.type != LinearSolver::STRUMPACK &&
                  solver.linear.type != LinearSolver::STRUMPACK_MP,
              "Linear solver STRUMPACK requested but Palace was not built with STRUMPACK "
              "support!");
#endif
#if !defined(MFEM_USE_MUMPS)
  MFEM_VERIFY(solver.linear.type != LinearSolver::MUMPS,
              "Linear solver MUMPS requested but Palace was not built with MUMPS support!");
#endif
#if !defined(MFEM_USE_CUDSS)
  MFEM_VERIFY(solver.linear.type != LinearSolver::CUDSS,
              "Linear solver cuDSS requested but Palace was not built with cuDSS support!");
#endif
#if !defined(PALACE_WITH_PARMETIS)
  if (solver.linear.sym_factorization == SymbolicFactorization::PARMETIS)
  {
    Mpi::Warning("ParMETIS column ordering requested but Palace was not built with "
                 "ParMETIS support, using METIS instead!\n");
    solver.linear.sym_factorization = SymbolicFactorization::METIS;
  }
#endif

  // Sensitivities are available for the capacitances and inductances of electrostatic and
  // magnetostatic problems, and for the frequencies and quality factors of eigenmode
  // problems.
  if (!sensitivity.empty())
  {
    // Shape sensitivities, from velocities or the gradient, as opposed to the derivatives
    // with respect to material and lumped port properties alone.
    const bool shape = !sensitivity.velocities.empty() || sensitivity.gradient;
    MFEM_VERIFY(problem.type == ProblemType::ELECTROSTATIC ||
                    problem.type == ProblemType::MAGNETOSTATIC ||
                    problem.type == ProblemType::EIGENMODE,
                "\"Sensitivity\" is only available for electrostatic, magnetostatic and "
                "eigenmode problems!");
    MFEM_VERIFY(
        problem.type != ProblemType::EIGENMODE ||
            (boundaries.waveport.empty() && boundaries.floquetport.empty() &&
             std::ranges::all_of(boundaries.periodic.wave_vector,
                                 [](double k) { return k == 0.0; })),
        "\"Sensitivity\" is not available for eigenmode problems with wave ports or "
        "Floquet periodicity!");
    MFEM_VERIFY(domains.pml.empty(), "\"Sensitivity\" is not available with PML regions!");
    MFEM_VERIFY(
        problem.type != ProblemType::EIGENMODE ||
            std::ranges::none_of(domains.materials, [](const auto &material)
                                 { return material.HasFrequencyDependentPermittivity(); }),
        "\"Sensitivity\" is not available for eigenmode problems with "
        "frequency-dependent permittivities!");
    if (problem.type == ProblemType::MAGNETOSTATIC)
    {
      const bool short_ports =
          boundaries.current.size() > 1 &&
          std::ranges::any_of(boundaries.current,
                              [this](const auto &source)
                              {
                                return source.second.inactive_port_mode.value_or(
                                           solver.magnetostatic.inactive_port_mode) ==
                                       InactivePortMode::SHORT;
                              });
      MFEM_VERIFY(boundaries.fluxloop.empty() && boundaries.superconductor.empty() &&
                      !short_ports,
                  "\"Sensitivity\" is not available for magnetostatic problems with flux "
                  "loops, superconductors or shorted inactive ports!");
      const bool coaxial_sources = std::ranges::any_of(
          boundaries.current,
          [](const auto &source)
          {
            return std::ranges::any_of(
                source.second.elements, [](const auto &element)
                { return element.coordinate_system == CoordinateSystem::CYLINDRICAL; });
          });
      MFEM_VERIFY(!shape || !coaxial_sources,
                  "\"Sensitivity\" \"Velocities\" and \"Gradient\" are not available with "
                  "coaxial surface current sources!");
    }
    MFEM_VERIFY(!shape || boundaries.periodic.boundary_pairs.empty(),
                "\"Sensitivity\" \"Velocities\" and \"Gradient\" are not available with "
                "periodic boundaries!");
  }

  // Configure settings for quadrature rules and partial assembly.
  BilinearForm::pa_order_threshold = solver.pa_order_threshold;
  fem::DefaultIntegrationOrder::p_trial = solver.order;
  fem::DefaultIntegrationOrder::q_order_jac = solver.q_order_jac;
  fem::DefaultIntegrationOrder::q_order_extra_pk = solver.q_order_extra;
  fem::DefaultIntegrationOrder::q_order_extra_qk = solver.q_order_extra;

  // The v1 default path (decisions 2377 / 2379): a correction block with the developer
  // switch names the parked options it selects, in one line (palace.json records the same
  // list as SurfaceResponse.Developer); the keys of a parked option the block does not
  // select are named in one warning.
  for (const auto *response :
       {solver.electrostatic.response_correction
            ? &*solver.electrostatic.response_correction
            : nullptr,
        solver.surface_response_correction ? &*solver.surface_response_correction
                                           : nullptr})
  {
    if (response && response->developer)
    {
      Mpi::Print("\nDEVELOPER OPTIONS: {}\n",
                 response->developer_options.empty()
                     ? std::string("none")
                     : fmt::format("{}", fmt::join(response->developer_options, ", ")));
    }
    if (response && !response->ignored_keys.empty())
    {
      Mpi::Warning("Response-correction keys ignored: {} (each configures only that "
                   "part of the correction, which this block does not select).\n",
                   fmt::join(response->ignored_keys, ", "));
    }
  }
}

void IoData::NondimensionalizeInputs(std::unique_ptr<mfem::Mesh> &mesh)
{
  // Lc is the reference length in [m], typically the largest domain dimension. Mesh
  // coordinates and iodata lengths are both in units of model.L0 [m]. No MPI — Lc must
  // already be set on all ranks (caller uses mesh::ComputeReferenceLength when needed).
  MFEM_VERIFY(!init, "NondimensionalizeInputs should only be called once!");
  MFEM_VERIFY(model.Lc > 0.0,
              "NondimensionalizeInputs requires model.Lc > 0.0; set it from the config "
              "or call mesh::ComputeReferenceLength before this hook.");
  init = true;

  // In the model field Lc is measured in units of L0.
  units = Units(model.L0, model.Lc * model.L0);

  // Mesh refinement parameters.
  config::Nondimensionalize(units, model.refinement);

  // Materials: conductivity and London penetration depth.
  for (auto &data : domains.materials)
  {
    config::Nondimensionalize(units, data);
  }
  for (auto &data : domains.pml)
  {
    config::Nondimensionalize(units, data);
  }

  // Probe location coordinates.
  for (auto &[idx, data] : domains.postpro.probe)
  {
    config::Nondimensionalize(units, data);
  }

  // Current dipole location coordinates.
  for (auto &[idx, data] : domains.current_dipole)
  {
    config::Nondimensionalize(units, data);
  }

  // Plane wave phase reference points.
  for (auto &[idx, data] : domains.plane_wave)
  {
    config::Nondimensionalize(units, data);
  }

  // Finite conductivity boundaries.
  for (auto &data : boundaries.conductivity)
  {
    config::Nondimensionalize(units, data);
  }

  // Impedance boundaries and lumped ports.
  for (auto &data : boundaries.impedance)
  {
    config::Nondimensionalize(units, data);
  }
  for (auto &data : boundaries.rational_impedance)
  {
    config::Nondimensionalize(units, data);
  }
  for (auto &data : boundaries.superconductor)
  {
    config::Nondimensionalize(units, data);
  }
  for (auto &[idx, data] : boundaries.lumpedport)
  {
    config::Nondimensionalize(units, data);
  }

  // Floquet periodic boundaries.
  config::Nondimensionalize(units, boundaries.periodic);

  // Wave port offset distance and voltage path coordinates.
  for (auto &[idx, data] : boundaries.waveport)
  {
    config::Nondimensionalize(units, data);
  }

  // Center coordinates for surface flux.
  for (auto &[idx, data] : boundaries.postpro.flux)
  {
    config::Nondimensionalize(units, data);
  }

  // Mode impedance voltage and current path coordinates.
  for (auto &[idx, data] : boundaries.postpro.impedance)
  {
    for (auto &pt : data.voltage_path)
    {
      for (auto &v : pt)
      {
        v /= units.GetMeshLengthRelativeScale();
      }
    }
    for (auto &pt : data.current_path)
    {
      for (auto &v : pt)
      {
        v /= units.GetMeshLengthRelativeScale();
      }
    }
  }

  // Mode voltage path coordinates.
  for (auto &[idx, data] : boundaries.postpro.voltage)
  {
    for (auto &pt : data.voltage_path)
    {
      for (auto &v : pt)
      {
        v /= units.GetMeshLengthRelativeScale();
      }
    }
  }

  // Dielectric interface thickness.
  for (auto &[idx, data] : boundaries.postpro.dielectric)
  {
    config::Nondimensionalize(units, data);
  }

  // Convert from GHz to non-dimensional angular frequency (adds the 2pi):
  // 1/ns -> rad/ns -> non-dim units.
  config::Nondimensionalize(units, solver.eigenmode);
  config::Nondimensionalize(units, solver.driven);
  config::Nondimensionalize(units, solver.transient);

  // Surface-response correction patch origins and local reference points are specified in
  // mesh length units. The local basis-point file is converted when it is read by the
  // response operator.
  if (solver.electrostatic.response_correction)
  {
    const double scale = units.GetMeshLengthRelativeScale();
    for (auto &patch : solver.electrostatic.response_correction->patches)
    {
      for (auto &x : patch.origin)
      {
        x /= scale;
      }
      for (auto &reference : patch.conductor_references)
      {
        for (auto &x : reference)
        {
          x /= scale;
        }
      }
    }
  }

  // Nondimensionalize Floquet reference frequency (GHz -> nondimensional angular
  // frequency).
  if (boundaries.periodic.floquet_reference_freq > 0.0)
  {
    boundaries.periodic.floquet_reference_freq =
        2 * std::numbers::pi *
        units.Nondimensionalize<Units::ValueType::FREQUENCY>(
            boundaries.periodic.floquet_reference_freq);
  }

  // Scale the serial mesh vertices on ranks that hold one. The ParMesh constructed later
  // by mesh::Partition inherits the scaled coordinates.
  if (mesh)
  {
    mesh::NondimensionalizeMesh(*mesh, units.GetMeshLengthRelativeScale());
  }

  // Print some information.
  Mpi::Print("\nCharacteristic length and time scales:\n Lc = {:.3e} m, tc = {:.3e} ns\n",
             units.GetScaleFactor<Units::ValueType::LENGTH>(),
             units.GetScaleFactor<Units::ValueType::TIME>());
}

}  // namespace palace
